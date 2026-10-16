// Synthetic, data-free timing checks. Build using the existing ROOT test convention:
// g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
//   tests/efficiencyMTMulti_timing_test.cc $(root-config --libs) \
//   -o /tmp/efficiency_timing_test && /tmp/efficiency_timing_test
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"
#include <unistd.h>

namespace {
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

Candidate triplet()
{
    Candidate candidate;
    candidate.s2Indices = {0};
    candidate.s3Indices = {1};
    candidate.s4Indices = {2};
    candidate.tMin = 0;
    candidate.tMax = 2;
    return candidate;
}

Hits hitsFor(double residual = 0)
{
    Hits hits(3);
    for (int i = 0; i < 3; ++i) {
        hits[i].sectorType = i + 2;
        hits[i].pos = XYZVectorF((i - 1) * 300, i == 1 ? residual : 0, 0);
        hits[i].time = i;
    }
    return hits;
}

void testModels()
{
    const auto candidate = triplet();
    auto hits = hitsFor();
    // Arc coordinates are [-300,0,300]. Check both direction hypotheses independently.
    for (int sign : {1, -1}) {
        for (int i = 0; i < 3; ++i)
            hits[i].time = 10 + sign * (i - 1) * 300 / SPEED_OF_LIGHT_MM_PER_NS;
        const auto fit = s234TimeConsistency(candidate, hits);
        CHECK(fit.valid && fit.fixedSpeedValid);
        CHECK(fit.fixedSpeedDirection == sign);
        CHECK(fit.rms < 1e-6 && fit.fixedSpeedBestRMS < 1e-6);
        CHECK(std::fabs(fit.deltaRMS) < 1e-6);
        for (std::size_t h = 0; h < 2; ++h) {
            const int hypothesisSign = h == 0 ? 1 : -1;
            double intercept = 0, sum = 0;
            for (int i = 0; i < 3; ++i)
                intercept += (hits[i].time - hypothesisSign * (i - 1) *
                              300 / SPEED_OF_LIGHT_MM_PER_NS) / 3;
            for (int i = 0; i < 3; ++i) {
                const double r = hits[i].time - intercept -
                    hypothesisSign * (i - 1) * 300 / SPEED_OF_LIGHT_MM_PER_NS;
                sum += r * r;
            }
            CHECK(std::fabs(fit.fixedSpeedT0[h] - intercept) < 1e-12);
            CHECK(std::fabs(fit.fixedSpeedSumSquares[h] - sum) < 1e-12);
            CHECK(std::fabs(fit.fixedSpeedRMS[h] - std::sqrt(sum / 3)) < 1e-12);
        }
    }
    for (int i = 0; i < 3; ++i) hits[i].time = 10 + 5 * (i - 1);
    auto fit = s234TimeConsistency(candidate, hits);
    CHECK(fit.rms < 1e-12);
    CHECK(std::fabs(fit.slowness - 5.0 / 300) < 1e-12);
    CHECK(std::fabs(fit.fixedSpeedBestRMS -
        std::sqrt(2.0 / 3) * (5 - 300 / SPEED_OF_LIGHT_MM_PER_NS)) < 1e-12);
    CHECK(fit.deltaRMS > S234_DELTA_RMS_NEAR_ZERO);
    // Nonlinear times have an analytically known free-slope residual.
    hits[0].time = 0; hits[1].time = 3; hits[2].time = 0;
    fit = s234TimeConsistency(candidate, hits);
    CHECK(std::fabs(fit.rms - std::sqrt(2.0)) < 1e-12);
    CHECK(fit.fixedSpeedDirection == 1 && fit.deltaRMS >= 0);
    for (auto& hit : hits) hit.time = 7;
    fit = s234TimeConsistency(candidate, hits);
    CHECK(fit.rms == 0 && fit.fixedSpeedDirection == 1);
    CHECK(std::fabs(fit.fixedSpeedBestRMS -
                    std::sqrt(2.0 / 3) * 300 / SPEED_OF_LIGHT_MM_PER_NS) < 1e-12);
    hits[1].time = std::numeric_limits<float>::quiet_NaN();
    fit = s234TimeConsistency(candidate, hits);
    CHECK(!fit.valid && !fit.fixedSpeedValid && fit.fixedSpeedDirection == 0);
    hits = hitsFor();
    hits[1].pos = XYZVectorF(std::numeric_limits<float>::infinity(), 0, 0);
    CHECK(!s234TimeConsistency(candidate, hits).valid);
    hits = hitsFor();
    hits[2].pos = hits[0].pos;
    CHECK(!s234TimeConsistency(candidate, hits).valid);
}

std::vector<std::string> columns(const std::string& row)
{
    std::istringstream input(row);
    std::vector<std::string> result;
    std::string value;
    while (std::getline(input, value, ',')) result.push_back(value);
    return result;
}

void testEfficiencyIntervals()
{
    TGraphAsymmErrors graph;
    addEfficiencyPoint(graph, -1, 0, 0);
    CHECK(graph.GetN() == 0);
    TH1D passed("testPass", "", 3, 0, 3), total("testTotal", "", 3, 0, 3);
    for (int i = 0; i < 3; ++i) {
        passed.SetBinContent(i + 1, i);
        total.SetBinContent(i + 1, 2);
        addEfficiencyPoint(graph, i, i, 2);
    }
    TEfficiency expected(passed, total);
    expected.SetStatisticOption(TEfficiency::kFCP);
    expected.SetConfidenceLevel(INEFFICIENCY_CL);
    for (int i = 0; i < 3; ++i) {
        CHECK(graph.GetPointY(i) == expected.GetEfficiency(i + 1));
        CHECK(std::fabs(graph.GetErrorYlow(i) - expected.GetEfficiencyErrorLow(i + 1)) < 1e-12);
        CHECK(std::fabs(graph.GetErrorYhigh(i) - expected.GetEfficiencyErrorUp(i + 1)) < 1e-12);
    }
    CHECK(graph.GetErrorYhigh(0) > 0 && graph.GetErrorYlow(2) > 0);
}

void testRegionBoundaries()
{
    const auto base = std::filesystem::temp_directory_path() /
        ("s234_regions_" + std::to_string(getpid()));
    std::filesystem::create_directories(base);
    const auto previous = selectionOptions.outputDir;
    selectionOptions.outputDir = base.string();
    slotDiagnostics.resize(1);
    for (const auto& values : {std::array{6., 7., 100.}, std::array{6., 7.5, 100.},
                              std::array{7.5, 8., 101.}, std::array{8., 9., 101.},
                              std::array{6., 8.25, 101.}}) {
        CandidateDiagnostic record{};
        record.quality = CandidateQuality::valid;
        record.time.valid = record.time.fixedSpeedValid = true;
        record.time.rms = values[0];
        record.time.fixedSpeedBestRMS = values[1];
        record.time.deltaRMS = values[1] - values[0];
        record.residualMM = values[2];
        record.response.side0 = 8;
        slotDiagnostics[0].s234.push_back(std::move(record));
    }
    // Invalid paired timing must not enter either reference.
    CandidateDiagnostic invalid{};
    invalid.quality = CandidateQuality::valid;
    invalid.time.valid = true;
    slotDiagnostics[0].s234.push_back(std::move(invalid));
    writeS234TimingRegions();
    std::ifstream csv(plotPath("S234_timingSidebands.csv"));
    std::string row;
    std::getline(csv, row);
    const std::array<int, 8> expected{1, 1, 0, 1, 1, 0, 2, 1};
    while (std::getline(csv, row)) {
        const auto c = columns(row);
        CHECK(c.size() == 16);
        if (c.size() != 16 || c[2] != "all_valid_timing") continue;
        CHECK(std::stoll(c[3]) == 5);
        CHECK(std::stoll(c[4]) == expected[c[1][0] - 'A']);
        if (c[1] == "G") CHECK(std::stod(c[12]) == 7.75);
        if (std::stoll(c[4]) && c[6] == "side1") {
            CHECK(std::stod(c[9]) == 0);
            CHECK(std::stod(c[11]) > 0);
        }
    }
    slotDiagnostics.clear();
    writeS234TimingRegions();
    TFile empty(plotPath("S234_timingSidebands.root").c_str());
    auto* graph = empty.Get<TGraphAsymmErrors>("regionEfficiency_all_valid_timing_combined_OR");
    CHECK(graph && graph->GetN() == 0);
    empty.Close();
    selectionOptions.outputDir = previous;
    std::filesystem::remove_all(base);
}

void testOutputs()
{
    namespace fs = std::filesystem;
    const auto previous = fs::current_path();
    const fs::path base = fs::temp_directory_path() /
        ("s234_timing_" + std::to_string(getpid()));
    fs::create_directories(base / "run" / "dir");
    fs::create_directories(base / "plots" / "efficiency");
    fs::current_path(base / "run" / "dir");
    slotDiagnostics.resize(2);
    int index = 0;
    for (double residual : {0., 20., 21., 100., 101., 600., 50.}) {
        auto hits = hitsFor(residual);
        if (index == 6) hits[1].time = std::numeric_limits<float>::quiet_NaN();
        std::vector<CandidateDiagnostic> records;
        const auto selected = selectS234({triplet()}, hits, {}, 1, 2, index, records);
        CHECK(selected == (residual <= NOMINAL_S234_DISTANCE_MM ? 1u : 0u));
        auto& record = records.front();
        CHECK(record.quality == CandidateQuality::valid);
        CHECK(std::fabs(record.residualMM - residual) < 1e-10);
        // Avoid hit-level debug dumps; exercise the unchanged S1 aggregation directly.
        record.failure.reset();
        record.response.side0 = index % 2 == 0 ? MIN_PE_THRESHOLD : 0;
        record.response.side1 = index % 3 == 0 ? MIN_PE_THRESHOLD : 0;
        for (int layer = 0; layer < N_LAYERS; ++layer) {
            record.response.layerSide[2 * layer] = record.response.side0;
            record.response.layerSide[2 * layer + 1] = record.response.side1;
        }
        record.response.s1Coincidences = 1;
        record.response.timeCompatibleS1 = 1;
        slotDiagnostics[index++ % 2].s234.push_back(std::move(record));
    }
    aggregateDiagnostics();
    CHECK(s234Stability.reference.retained == 7);
    CHECK(s234Stability.trackQuality.passNominal == 5);
    CHECK(modeS234.totalCandidates == 5);
    CHECK(s234Stability.invalidTime == 1);
    CHECK(slotDiagnostics.empty());
    // The region writer must have seen the records before aggregateDiagnostics cleared them.
    std::ifstream regions(plotPath("S234_timingSidebands.csv"));
    std::string regionRow;
    std::getline(regions, regionRow);
    int regionRows = 0;
    while (std::getline(regions, regionRow)) {
        const auto c = columns(regionRow);
        CHECK(c.size() == 16);
        if (c.size() != 16) continue;
        const bool all = c[2] == "all_valid_timing";
        CHECK(std::stoll(c[3]) == (all ? 6 : 4));
        if (c[1] == "A") {
            CHECK(std::stoll(c[4]) == (all ? 6 : 4));
            if (c[6] == "combined_OR")
                CHECK(std::stoll(c[8]) == (all ? 4 : 3));
        }
        if (c[1] == "C") {
            CHECK(std::stoll(c[4]) == 0);
            CHECK(std::isnan(std::stod(c[9])));
        } else if (std::stoll(c[4]) > 0) {
            const double efficiency = std::stod(c[9]);
            CHECK(efficiency == std::stoll(c[8]) / std::stod(c[4]));
            CHECK(std::stod(c[10]) <= efficiency && std::stod(c[11]) >= efficiency);
        }
        ++regionRows;
    }
    CHECK(regionRows == 48);
    TFile regionRoot(plotPath("S234_timingSidebands.root").c_str());
    auto* regionGraph = regionRoot.Get<TGraphAsymmErrors>(
        "regionEfficiency_all_valid_timing_combined_OR");
    CHECK(regionGraph && regionGraph->GetN() > 0);
    if (regionGraph && regionGraph->GetN() > 0) {
        CHECK(regionGraph->GetPointY(0) == 4.0 / 6);
        CHECK(regionGraph->GetErrorYlow(0) > 0 && regionGraph->GetErrorYhigh(0) > 0);
    }
    regionRoot.Close();
    for (const char* reference : {"all_valid_timing", "nominal_valid_timing"})
        for (const char* side : RESPONSE_SIDE_NAMES)
            CHECK(fs::file_size(plotPath("S234_timingSidebands_" + std::string(reference) +
                                        "_" + side + ".pdf")) > 0);
    writeS234Stability();
    writeS234LineFitQuality();
    writeS234TimeConsistency();
    for (const auto& [file, graphName] : {
             std::pair{"S234_lineFitQuality.root", "lineFitEfficiency_combined_OR"},
             std::pair{"S234_timeConsistency.root", "timeConsistencyEfficiency_combined_OR"}}) {
        TFile scan(plotPath(file).c_str());
        auto* graph = scan.Get<TGraphAsymmErrors>(graphName);
        CHECK(graph && graph->GetN() > 0);
        if (graph)
            for (int i = 0; i < graph->GetN(); ++i)
                CHECK(graph->GetErrorYlow(i) > 0 || graph->GetErrorYhigh(i) > 0);
    }
    TFile root(plotPath("S234_timingComparison.root").c_str());
    auto* tree = root.Get<TTree>("timingCandidates");
    CHECK(tree && tree->GetEntries() == 7);
    if (tree) {
        for (const char* name : {"residualMM", "lineFitQMM2", "freeSlopeRMS",
             "fixedSpeedBestRMS", "fixedSpeedDirection", "deltaRMS", "fixedSpeedRMS",
             "fixedSpeedSumSquares", "fixedSpeedT0", "s1Pass", "fixedSpeedValid"})
            CHECK(tree->GetBranch(name));
    }
    const std::array<const char*, 3> partitions{
        "tight_le_20_mm", "nominal_le_100_mm", "loose_tail_gt_100_mm"};
    const std::array<int, 3> retained{2, 5, 2}, valid{2, 4, 2};
    for (std::size_t p = 0; p < 3; ++p) {
        auto* hist = root.Get<TH2D>(("hS234FreeVsFixed_" + std::string(partitions[p])).c_str());
        CHECK(hist && hist->GetEntries() == valid[p]);
    }
    for (const char* name : {"hS234FixedRMSVsResidual", "hS234FixedRMSVsLog10Q",
                            "hS234DeltaRMSVsResidual", "hS234DeltaRMSVsLog10Q"}) {
        auto* hist = root.Get<TH2D>(name);
        CHECK(hist && hist->GetEntries() == (std::string(name).find("Log10Q") !=
                                            std::string::npos ? 5 : 6));
    }
    std::ifstream csv(plotPath("S234_timingComparison.csv"));
    std::string row;
    std::getline(csv, row);
    int rows = 0;
    while (std::getline(csv, row)) {
        const auto values = columns(row);
        CHECK(values.size() == 13);
        if (values.size() != 13) continue;
        const int p = rows / 3;
        CHECK(values[0] == partitions[p]);
        CHECK(std::stoi(values[3]) == retained[p]);
        CHECK(std::stoi(values[4]) == valid[p]);
        CHECK(std::stod(values[7]) >= std::stod(values[6]));
        CHECK(std::stod(values[9]) >= 0 && std::stod(values[9]) <= 1);
        CHECK(std::stod(values[12]) == std::stod(values[11]) / retained[p]);
        ++rows;
    }
    CHECK(rows == 9);
    for (const char* file : {"S234_timingComparison.pdf", "S234_spaceVsFixedSpeedTiming.pdf",
                            "S234_timingComparison.txt", "S234_timeConsistency.root"})
        CHECK(fs::file_size(plotPath(file)) > 0);
    root.Close();
    // Empty reference must produce summaries without filling NaN histogram entries.
    s234Stability = S234Stability{};
    writeS234TimingComparison();
    TFile empty(plotPath("S234_timingComparison.root").c_str());
    CHECK(empty.Get<TTree>("timingCandidates")->GetEntries() == 0);
    CHECK(empty.Get<TH2D>("hS234FixedRMSVsResidual")->GetEntries() == 0);
    empty.Close();
    // Deliberately inconsistent population must be rejected.
    s234Stability.reference.retained = 1;
    bool threw = false;
    try { writeS234TimingComparison(); }
    catch (const std::runtime_error&) { threw = true; }
    CHECK(threw);
    fs::current_path(previous);
    fs::remove_all(base);
}
} // namespace

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    initializeThresholds();
    testEfficiencyIntervals();
    testModels();
    testOutputs();
    testRegionBoundaries();
    if (failures) return 1;
    std::cout << "All S234 timing checks passed\n";
}
