// Synthetic, data-free checks of the S234 failure-vs-quality diagnostic.
// g++ -std=c++20 -O1 $(root-config --cflags) -Isrc
//   tests/efficiencyMTMulti_failureQuality_test.cc $(root-config --libs)
//   -lROOTDataFrame -o /tmp/efficiency_failure_quality_test
// /tmp/efficiency_failure_quality_test
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"
#include <map>
#include <unistd.h>

namespace {
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

constexpr float NaN = std::numeric_limits<float>::quiet_NaN();

S1CachedHit s1(float time, float limit0 = 20, float limit1 = 20)
{
    return {time, limit0, limit1, NO_LAYER_RESPONSE};
}

Candidate window(float tMin, float tMax)
{
    Candidate candidate;
    candidate.tMin = tMin;
    candidate.tMax = tMax;
    return candidate;
}

std::vector<std::string> columns(const std::string& row)
{
    std::istringstream input(row);
    std::vector<std::string> result;
    std::string value;
    while (std::getline(input, value, ',')) result.push_back(value);
    return result;
}

void testNearestS1()
{
    auto nearest = nearestS1Mismatch(window(0, 20), {s1(100), s1(NaN), s1(-40, 3, 4)});
    CHECK(nearest.finiteS1 == 2);
    // max(|-40-0|, |-40-20|) - 50 = 10 = |-40-10| + 20/2 - 50.
    CHECK(nearest.windowExcess == 10 && nearest.centerOffset == -50 && nearest.time == -40);
    CHECK(nearest.side0Limit == 3 && nearest.side1Limit == 4);
    nearest = nearestS1Mismatch(window(0, 20), {s1(NaN)});
    CHECK(nearest.finiteS1 == 0 && !nearest.valid());
    nearest = nearestS1Mismatch(window(NaN, 20), {s1(5)});
    CHECK(nearest.finiteS1 == 1 && !nearest.valid());
    // excess <= 0 exactly when evaluateCandidate accepts that S1, including the boundary.
    for (float time : {-30.f, -30.001f, 50.f, 50.001f, 10.f, 70.f, 71.f}) {
        const auto candidate = window(0, 20);
        const bool compatible = evaluateCandidate(candidate, {s1(time)}).timeCompatibleS1 == 1;
        CHECK(compatible == (nearestS1Mismatch(candidate, {s1(time)}).windowExcess <= 0));
    }
}

void testSideClassification()
{
    CandidateResponse response;
    response.s1Coincidences = response.timeCompatibleS1 = 1;
    response.side0 = 9;
    response.side1 = 3;
    CHECK(classifyS1Side(response, 8, 0) == S1Outcome::pass);
    CHECK(classifyS1Side(response, 8, 1) == S1Outcome::pass);
    CHECK(classifyS1Side(response, 8, 2) == S1Outcome::insufficient_layers_above_threshold);
    response.timeCompatibleS1 = 0;
    for (std::size_t side = 0; side < 3; ++side)
        CHECK(classifyS1Side(response, 8, side) == S1Outcome::no_time_compatible_s1);
}

CandidateDiagnostic record(int event, double residual, double rms, float tMin, float tMax,
                           const std::vector<S1CachedHit>& cache)
{
    CandidateDiagnostic result{};
    result.run = 1;
    result.subrun = 2;
    result.event = event;
    result.candidateIndex = residual <= NOMINAL_S234_DISTANCE_MM ? 0 : -1;
    result.quality = CandidateQuality::valid;
    result.residualMM = residual;
    result.lineFitQMM2 = residual * residual;
    result.time.valid = std::isfinite(rms);
    if (result.time.valid) result.time.rms = rms;
    result.tMin = tMin;
    result.tMax = tMax;
    const auto candidate = window(tMin, tMax);
    result.response = evaluateCandidate(candidate, cache);
    result.nearestS1 = nearestS1Mismatch(candidate, cache);
    return result;
}

void testWriter()
{
    namespace fs = std::filesystem;
    const auto base = fs::temp_directory_path() / ("s234_failure_quality_" + std::to_string(getpid()));
    fs::create_directories(base);
    const auto previous = selectionOptions.outputDir;
    selectionOptions.outputDir = base.string();
    slotDiagnostics.resize(2);
    auto& first = slotDiagnostics[0].s234;
    auto& second = slotDiagnostics[1].s234;
    first.push_back(record(0, 50, 2, 0, 20, {}));                     // A no S1, pass both
    first.push_back(record(1, 150, 2, 0, 20, {s1(100)}));             // B no time, timing only
    first.push_back(record(2, 50, NaN, 0, 150, {s1(75)}));            // C no time, span > 2W
    second.push_back(record(3, 10, 6, 0, 10, {s1(NaN)}));             // D no finite S1 time
    second.push_back(record(4, 20, 1, 0, 10, {s1(5, 9, 3)}));          // E side1-only failure
    second.push_back(record(5, 30, 1, 0, 10, {s1(5, 10, 10)}));        // F passes
    second.push_back(record(6, 200, 7, 0, 10, {s1(5, 5, 5)}));         // G insufficient
    CandidateDiagnostic ambiguous{};
    ambiguous.quality = CandidateQuality::ambiguous;
    second.push_back(std::move(ambiguous));
    aggregateDiagnostics();
    CHECK(slotDiagnostics.empty());

    // category/side -> {total, spatialEval, timingEval, passSpatial, passTiming, passBoth}
    std::map<std::string, std::array<long long, 6>> expected{
        {"no_s1_coincidence/combined_OR", {1, 1, 1, 1, 1, 1}},
        {"no_time_compatible_s1/combined_OR", {3, 3, 2, 2, 1, 0}},
        {"insufficient_layers_above_threshold/combined_OR", {1, 1, 1, 0, 0, 0}},
        {"all_failures/combined_OR", {5, 5, 4, 3, 2, 1}},
        {"insufficient_layers_above_threshold/side0", {1, 1, 1, 0, 0, 0}},
        {"insufficient_layers_above_threshold/side1", {2, 2, 2, 1, 1, 1}},
        {"all_failures/side1", {6, 6, 5, 4, 3, 2}}};
    std::ifstream summary(plotPath("S234_failureQualitySummary.csv"));
    std::string row;
    std::getline(summary, row);
    int rows = 0;
    while (std::getline(summary, row)) {
        const auto c = columns(row);
        CHECK(c.size() == 23);
        if (c.size() != 23) continue;
        ++rows;
        CHECK(c[2] == "8" && std::stoll(c[3]) == 7);
        const auto found = expected.find(c[0] + "/" + c[1]);
        if (found == expected.end()) continue;
        for (std::size_t i = 0; i < 6; ++i) CHECK(std::stoll(c[5 + i]) == found->second[i]);
        const double fraction = std::stod(c[17]);
        CHECK(fraction == static_cast<double>(found->second[5]) / found->second[0]);
        CHECK(std::stod(c[18]) <= fraction && std::stod(c[19]) >= fraction);
    }
    CHECK(rows == 12);

    TFile root(plotPath("S234_failedCandidates_qualityDiagnostics.root").c_str());
    auto* tree = root.Get<TTree>("failedCandidates");
    CHECK(tree && tree->GetEntries() == 6);
    if (tree) {
        for (const char* name : {"run", "subrun", "event", "candidateIndex", "category",
                                 "hasSpatial", "hasTiming", "passSpatial", "passTiming",
                                 "passBoth", "residualMM", "lineFitQMM2", "freeRMS",
                                 "fixedBestRMS", "deltaRMS", "tMin", "tMax", "span", "mid",
                                 "centerOffset", "windowExcess", "structurallyImpossible"})
            CHECK(tree->GetBranch(name));
        CHECK(tree->GetEntries("event == 1 && centerOffset == 90 && windowExcess == 50") == 1);
        CHECK(tree->GetEntries("event == 2 && structurallyImpossible && windowExcess == 25") == 1);
        CHECK(tree->GetEntries("event == 3 && finiteTimeS1 == 0") == 1);
        CHECK(tree->GetEntries("event == 5") == 0);
    }
    auto* summaryTree = root.Get<TTree>("failureQualitySummary");
    CHECK(summaryTree && summaryTree->GetEntries() == 12);
    auto* excess = root.Get<TH1D>("hS234NoTimeS1WindowExcess");
    CHECK(excess && excess->GetEntries() == 2);
    root.Close();

    std::ifstream mismatch(plotPath("S234_noTimeCompatibleS1_mismatchSummary.csv"));
    std::map<std::string, std::string> values;
    std::getline(mismatch, row);
    while (std::getline(mismatch, row)) {
        const auto c = columns(row);
        if (c.size() == 2) values[c[0]] = c[1];
    }
    CHECK(values["total"] == "3" && values["measured"] == "2");
    CHECK(values["no_finite_s1_time"] == "1" && values["structurally_impossible_span_gt_2W"] == "1");
    CHECK(values["nearest_s1_later"] == "1" && values["nearest_s1_at_mid"] == "1");
    CHECK(values["recovered_within_extra_25"] == "1" && values["recovered_within_extra_50"] == "2");

    for (const char* category : {"no_s1_coincidence", "no_time_compatible_s1",
                                 "insufficient_layers_above_threshold"}) {
        for (const char* side : RESPONSE_SIDE_NAMES) {
            const std::string stem = "S234_failureQuality_" + std::string(category) + "_" + side;
            CHECK(fs::file_size(plotPath(stem + ".pdf")) > 0);
            CHECK(fs::file_size(plotPath(stem + ".csv")) > 0);
        }
    }
    for (const char* file : {"S234_failureQualitySummary.txt",
                             "S234_failedCandidates_qualityDiagnostics.csv",
                             "S234_noTimeCompatibleS1_mismatch.pdf"})
        CHECK(fs::file_size(plotPath(file)) > 0);

    // Empty input still writes consistent outputs.
    s234Stability = S234Stability{};
    writeS234FailureQuality();
    TFile empty(plotPath("S234_failedCandidates_qualityDiagnostics.root").c_str());
    CHECK(empty.Get<TTree>("failedCandidates")->GetEntries() == 0);
    empty.Close();
    selectionOptions.outputDir = previous;
    fs::remove_all(base);
}
} // namespace

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    initializeThresholds();
    testNearestS1();
    testSideClassification();
    testWriter();
    if (failures) return 1;
    std::cout << "All S234 failure-quality checks passed\n";
}
