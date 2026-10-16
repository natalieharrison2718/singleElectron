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
        record.response.s1Coincidences = 1;
        record.response.timeCompatibleS1 = 1;
        slotDiagnostics[index++ % 2].s234.push_back(std::move(record));
    }
    aggregateDiagnostics();
    CHECK(s234Stability.reference.retained == 7);
    CHECK(s234Stability.trackQuality.passNominal == 5);
    CHECK(modeS234.totalCandidates == 5);
    CHECK(s234Stability.invalidTime == 1);
    writeS234TimeConsistency();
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
    testModels();
    testOutputs();
    if (failures) return 1;
    std::cout << "All S234 timing checks passed\n";
}
