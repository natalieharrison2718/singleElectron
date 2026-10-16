// Synthetic, data-free checks of the S234 failure-composition diagnostic.
// g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
//   tests/efficiencyMTMulti_failureComposition_test.cc $(root-config --libs) \
//   -lROOTDataFrame -o /tmp/efficiency_failure_composition_test && \
//   /tmp/efficiency_failure_composition_test
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"
#include <unistd.h>

namespace {
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

constexpr int NO_S1 = 0, NO_TIME = 1, INSUFFICIENT = 2;

CandidateDiagnostic record(int run, int subrun, int event, double residual,
                           long long s1, long long compatible, float side0 = -1, float side1 = -1)
{
    CandidateDiagnostic r{};
    r.run = run;
    r.subrun = subrun;
    r.event = event;
    r.candidateIndex = -1;
    r.quality = CandidateQuality::valid;
    r.residualMM = residual;
    r.lineFitQMM2 = residual * residual;
    r.response.s1Coincidences = s1;
    r.response.timeCompatibleS1 = compatible;
    if (compatible > 0) {
        r.response.side0 = side0;
        r.response.side1 = side1;
    }
    return r;
}

// Event A: no S1. Event B: one no-time candidate plus one side0-only passing candidate.
// Event C: side1-only pass. Event D: insufficient + no-time. Event E: excluded (ambiguous).
std::vector<CandidateDiagnostic> population()
{
    std::vector<CandidateDiagnostic> records;
    records.push_back(record(1, 1, 1, 10, 0, 0));          // a1: no S1
    records.push_back(record(1, 1, 2, 10, 2, 0));          // b1: no time-compatible S1
    records.push_back(record(1, 1, 2, 200, 2, 1, 20, 0));  // b2: side0 pass only
    records.push_back(record(1, 1, 3, 50, 1, 1, 0, 9));    // c1: side1 pass only
    records.push_back(record(1, 2, 3, 600, 1, 1, 3, 3));   // d1: insufficient
    records.push_back(record(1, 2, 3, 5, 1, 0));           // d2: no time-compatible S1
    auto ambiguous = record(1, 1, 4, 1, 1, 1, 100, 100);
    ambiguous.quality = CandidateQuality::ambiguous;
    records.push_back(std::move(ambiguous));
    return records;
}

FailureCompositionResult compute(const std::vector<CandidateDiagnostic>& records)
{
    std::vector<const CandidateDiagnostic*> pointers;
    for (const auto& r : records) pointers.push_back(&r);
    return computeS234FailureComposition(pointers);
}

const CompositionPoint* find(const FailureCompositionResult& result,
                             const std::string& scan, const std::string& name)
{
    for (const auto& point : result.points)
        if (point.selection.scan == scan && point.selection.name == name) return &point;
    return nullptr;
}

void expectCounts(const CompositionCounts& c, long long selected, long long passes,
                  std::array<long long, 3> categories, int line)
{
    if (c.selected != selected || c.passes != passes || c.category != categories) {
        ++failures;
        std::cerr << "FAILED counts (line " << line << "): selected=" << c.selected
                  << " passes=" << c.passes << " categories=" << c.category[0] << ','
                  << c.category[1] << ',' << c.category[2] << '\n';
    }
    CHECK(c.category[0] + c.category[1] + c.category[2] == c.failures());
}

void testSideClassification()
{
    CandidateResponse response;
    response.s1Coincidences = 1;
    response.timeCompatibleS1 = 1;
    response.side0 = 8;
    response.side1 = 7.99f;
    CHECK(classifyS1Side(response, 0, 8) == classifyS1(response, 8));
    CHECK(classifyS1Side(response, 0, 8) == S1Outcome::pass);
    CHECK(classifyS1Side(response, 1, 8) == S1Outcome::pass);
    CHECK(classifyS1Side(response, 2, 8) == S1Outcome::insufficient_layers_above_threshold);
    response.timeCompatibleS1 = 0;
    for (int side = 0; side < 3; ++side)
        CHECK(classifyS1Side(response, side, 8) == S1Outcome::no_time_compatible_s1);
    response.s1Coincidences = 0;
    for (int side = 0; side < 3; ++side)
        CHECK(classifyS1Side(response, side, 8) == S1Outcome::no_s1_coincidence);
}

void testCompositionCounts()
{
    selectionOptions = SelectionOptions{};
    const auto records = population();
    const auto result = compute(records);
    CHECK(result.built == 7 && result.ambiguous == 1);
    CHECK(result.reference[0] == 6 && result.reference[1] == 4);

    const auto* none = find(result, "cutflow", "none");
    CHECK(none);
    if (!none) return;
    // Candidate level, side-specific: categories follow each side's own response.
    expectCounts(none->counts[0][0], 6, 2, {1, 2, 1}, __LINE__);
    expectCounts(none->counts[0][1], 6, 1, {1, 2, 2}, __LINE__);
    expectCounts(none->counts[0][2], 6, 1, {1, 2, 2}, __LINE__);
    // Event level: B has one passing and one failing candidate -> passes (combined).
    expectCounts(none->counts[1][0], 4, 2, {1, 0, 1}, __LINE__);
    expectCounts(none->counts[1][1], 4, 1, {1, 0, 2}, __LINE__);
    // Side1: B's passing candidate fails side1; b2 has a compatible S1 -> insufficient.
    expectCounts(none->counts[1][2], 4, 1, {1, 0, 2}, __LINE__);

    // Fraction of failures differs from inefficiency and from fraction of selected.
    const auto& c = none->counts[0][0];
    const auto frac = fractionCP(c.category[NO_TIME], c.failures());
    const auto ineff = fractionCP(c.failures(), c.selected);
    CHECK(frac.value == 0.5);
    CHECK(std::fabs(ineff.value - 4.0 / 6) < 1e-15);
    CHECK(std::fabs(static_cast<double>(c.category[NO_TIME]) / c.selected - 1.0 / 3) < 1e-15);
    double sum = 0;
    for (int k = 0; k < 3; ++k) sum += fractionCP(c.category[k], c.failures()).value;
    CHECK(std::fabs(sum - 1.0) < 1e-15);
    // Intervals agree with TEfficiency kFCP.
    TH1D passed("p", "", 1, 0, 1), total("t", "", 1, 0, 1);
    passed.SetBinContent(1, c.category[NO_TIME]);
    total.SetBinContent(1, c.failures());
    TEfficiency expected(passed, total);
    expected.SetStatisticOption(TEfficiency::kFCP);
    expected.SetConfidenceLevel(INEFFICIENCY_CL);
    CHECK(std::fabs(frac.low - (frac.value - expected.GetEfficiencyErrorLow(1))) < 1e-12);
    CHECK(std::fabs(frac.high - (frac.value + expected.GetEfficiencyErrorUp(1))) < 1e-12);

    // Removing b2 (residual 200) turns event B into a no-time-compatible failure.
    const auto* d100 = find(result, "legacy_residual_mm", "residual_le_100_mm");
    CHECK(d100);
    if (d100) {
        expectCounts(d100->counts[0][0], 4, 1, {1, 2, 0}, __LINE__);
        expectCounts(d100->counts[1][0], 4, 1, {1, 2, 0}, __LINE__);
    }
    // All selected fail: inefficiency 1 while category fractions are 1/3 and 2/3.
    const auto* d10 = find(result, "legacy_residual_mm", "residual_le_10_mm");
    CHECK(d10);
    if (d10) {
        expectCounts(d10->counts[0][0], 3, 0, {1, 2, 0}, __LINE__);
        expectCounts(d10->counts[1][0], 3, 0, {1, 2, 0}, __LINE__);
        CHECK(fractionCP(d10->counts[0][0].failures(), 3).value == 1.0);
    }

    // Nested scans: selected counts never increase as cuts tighten.
    for (const auto& scan : result.scans) {
        long long previous = std::numeric_limits<long long>::max();
        for (const auto& point : result.points) {
            if (point.selection.scan != scan.scan || !point.selection.configured) continue;
            for (int level = 0; level < 2; ++level)
                CHECK(point.counts[level][0].selected <= result.reference[level]);
            CHECK(point.counts[0][0].selected <= previous);
            previous = point.counts[0][0].selected;
        }
    }
    // Weighted scan is reported unavailable and never substituted.
    bool weightedListed = false;
    for (const auto& scan : result.scans) {
        if (scan.scan == "weighted_chi2ndof") {
            weightedListed = true;
            CHECK(!scan.available);
        }
        if (scan.scan == "S23") CHECK(!scan.available);
    }
    CHECK(weightedListed);
    for (const auto& point : result.points) CHECK(point.selection.scan != "weighted_chi2ndof");
    // Unconfigured cutflow stages are NA (no counts), not copies of the reference.
    for (const char* stage : {"spatial", "spatial_plus_free_rms", "spatial_plus_timing_delta"}) {
        const auto* point = find(result, "cutflow", stage);
        CHECK(point && !point->selection.configured && point->counts[0][0].selected == 0);
    }
}

void testTimingOutcomes()
{
    selectionOptions = SelectionOptions{};
    auto records = population();
    records[1].time.valid = records[1].time.fixedSpeedValid = true;
    records[1].time.rms = 2;
    records[1].time.fixedSpeedBestRMS = 3;
    records[1].time.deltaRMS = 1;
    records[2].time.valid = records[2].time.fixedSpeedValid = true;
    records[2].time.rms = 1;
    records[2].time.fixedSpeedBestRMS = 2;
    records[2].time.deltaRMS = 1;
    records[3].time.valid = records[3].time.fixedSpeedValid = true;
    records[3].time.rms = 3;
    records[3].time.fixedSpeedBestRMS = 4;
    records[3].time.deltaRMS = 1;
    std::vector<const CandidateDiagnostic*> pointers;
    for (const auto& r : records) pointers.push_back(&r);
    const auto result = computeS234TimingByS1Outcome(pointers);
    const TimingOutcomeSlice* baseline = nullptr;
    const TimingOutcomeSlice* distance100 = nullptr;
    for (const auto& slice : result.slices) {
        if (slice.selection.scan == "cutflow" && slice.selection.name == "none")
            baseline = &slice;
        if (slice.selection.scan == "legacy_residual_mm" &&
            slice.selection.name == "residual_le_100_mm")
            distance100 = &slice;
    }
    CHECK(baseline && distance100);
    if (baseline) {
        CHECK((baseline->outcomes == std::array<long long, 4>{1, 2, 1, 2}));
        CHECK(baseline->metrics[0][0].values.size() == 1);
        CHECK(baseline->metrics[0][0].quantile(TimingMetricSummary::Quantile::median) == 2);
        CHECK(baseline->metrics[0][1].values.size() == 1);
        CHECK(baseline->metrics[1][0].values.size() == 2);
        CHECK(baseline->metrics[1][0].quantile(TimingMetricSummary::Quantile::median) == 2);
        CHECK(baseline->metrics[1][1].quantile(TimingMetricSummary::Quantile::q25) == 2.5);
        CHECK(baseline->metrics[1][1].quantile(TimingMetricSummary::Quantile::q75) == 3.5);
    }
    if (distance100) {
        CHECK(distance100->outcomes[1] == 2);
        CHECK(distance100->outcomes[3] == 1);
        CHECK(distance100->metrics[1][0].values.size() == 1);
    }
}

void testZeroFailures()
{
    selectionOptions = SelectionOptions{};
    std::vector<CandidateDiagnostic> records;
    records.push_back(record(5, 0, 1, 1, 1, 1, 50, 50));
    records.push_back(record(5, 0, 2, 1, 1, 1, 50, 50));
    const auto result = compute(records);
    const auto* none = find(result, "cutflow", "none");
    CHECK(none);
    if (!none) return;
    for (int level = 0; level < 2; ++level)
        for (int side = 0; side < 3; ++side)
            expectCounts(none->counts[level][side], 2, 2, {0, 0, 0}, __LINE__);
    CHECK(std::isnan(fractionCP(0, 0).value) && std::isnan(fractionCP(0, 0).low));
    CHECK(fractionCP(0, 2).value == 0.0);
    // Empty reference also works.
    const auto empty = compute({});
    CHECK(empty.reference[0] == 0 && empty.reference[1] == 0);
}

void testConfiguredCutflowAndWeighted()
{
    selectionOptions = SelectionOptions{};
    selectionOptions.distanceMM = 100;
    selectionOptions.freeRMS = 2;
    selectionOptions.deltaRMS = 1;
    selectionOptions.spatialChi2NDoF = 3;
    selectionOptions.s2LongAxis = Axis{0, 1, 0};
    selectionOptions.s3LongAxis = Axis{0, 1, 0};
    selectionOptions.s4LongAxis = Axis{0, 1, 0};
    auto records = population();
    const std::array<double, 7> chi2{1, 2, 0.1, 5, 0.5, 2.5, 0};
    const std::array<double, 7> rms{1, 3, 1, 1, 1, 0.5, 0};
    const std::array<double, 7> delta{0.5, 0.5, 0.5, 0.5, 0.5, 2, 0};
    for (std::size_t i = 0; i < records.size(); ++i) {
        records[i].weightedStatus = SpatialFitStatus::valid;
        records[i].weightedChi2NDoF = chi2[i];
        records[i].time.valid = records[i].time.fixedSpeedValid = true;
        records[i].time.rms = rms[i];
        records[i].time.deltaRMS = delta[i];
    }
    records[2].weightedStatus = SpatialFitStatus::noConvergence; // must fail chi2 cuts
    const auto result = compute(records);
    // Spatial: chi2<=3 AND d<=100 -> a1, b1, d2 (b2 not converged, c1 chi2=5, d1 d=600).
    const auto* spatial = find(result, "cutflow", "spatial");
    const auto* free = find(result, "cutflow", "spatial_plus_free_rms");
    const auto* delta1 = find(result, "cutflow", "spatial_plus_timing_delta");
    CHECK(spatial && free && delta1);
    if (spatial && free && delta1) {
        CHECK(spatial->selection.configured && free->selection.configured &&
              delta1->selection.configured);
        CHECK(spatial->selection.definition.find("weighted spatial chi2/ndof <= 3") == 0);
        expectCounts(spatial->counts[0][0], 3, 0, {1, 2, 0}, __LINE__);
        expectCounts(free->counts[0][0], 2, 0, {1, 1, 0}, __LINE__);     // b1 rms 3 removed
        expectCounts(delta1->counts[0][0], 1, 0, {1, 0, 0}, __LINE__);   // d2 delta 2 removed
        expectCounts(delta1->counts[1][0], 1, 0, {1, 0, 0}, __LINE__);
    }
    bool available = false;
    for (const auto& scan : result.scans)
        if (scan.scan == "weighted_chi2ndof") available = scan.available;
    CHECK(available);
    const auto* chi2le1 = find(result, "weighted_chi2ndof", "chi2ndof_le_1");
    CHECK(chi2le1);
    if (chi2le1) expectCounts(chi2le1->counts[0][0], 2, 0, {1, 0, 1}, __LINE__); // a1, d1

    // Weighted fit is captured in selectS234 only when axes are configured.
    Candidate candidate{{0}, {1}, {2}, 0, 2};
    Hits hits(3);
    for (int i = 0; i < 3; ++i) {
        hits[i].sectorType = i + 2;
        hits[i].pos = XYZVectorF((i - 1) * 300, i == 1 ? 5 : 0, 0);
        hits[i].time = i;
    }
    std::vector<CandidateDiagnostic> selected;
    selectS234({candidate}, hits, {}, 1, 1, 1, selected);
    CHECK(selected.size() == 1 && selected[0].weightedStatus == SpatialFitStatus::valid &&
          std::isfinite(selected[0].weightedChi2NDoF));
    selectionOptions = SelectionOptions{};
    selected.clear();
    selectS234({candidate}, hits, {}, 1, 1, 1, selected);
    CHECK(selected.size() == 1 && selected[0].weightedStatus == SpatialFitStatus::notConfigured &&
          std::isnan(selected[0].weightedChi2NDoF));
}

void testJointCutsAndArguments()
{
    const auto parse = [](std::vector<std::string> arguments) {
        std::vector<char*> argv;
        for (auto& argument : arguments) argv.push_back(argument.data());
        return parseArguments(static_cast<int>(argv.size()), argv.data());
    };
    CHECK(parse({"efficiency", "--free-rms", "1.5", "--distance-mm", "300",
                "--output-dir", "/tmp/joint-plots"}));
    CHECK(selectionOptions.freeRMS == 1.5 && selectionOptions.distanceMM == 300);
    CHECK(selectionOptions.outputDir == "/tmp/joint-plots");
    for (const char* option : {"--free-rms", "--distance-mm"}) {
        for (const char* value : {"-1", "nan", "inf", "1x", "1e999"}) {
           bool threw = false;
           try { parse({"efficiency", option, value}); }
           catch (const std::invalid_argument&) { threw = true; }
           CHECK(threw);
        }
    }
    bool missingPath = false;
    try { parse({"efficiency", "--output-dir"}); }
    catch (const std::invalid_argument&) { missingPath = true; }
    CHECK(missingPath);
    CHECK(parse({"efficiency", "--free-rms", "1.5", "--distance-mm", "300"}));
    auto records = population();
    for (auto& r : records) {
        r.time.valid = true;
        r.time.rms = 1;
    }
    records[0].residualMM = 300;
    records[0].time.rms = 1.5; // both inclusive boundaries
    records[1].time.rms = std::nextafter(1.5, 2.0);
    records[2].residualMM = std::nextafter(300.0, 301.0);
    records[3].time.rms = std::numeric_limits<double>::quiet_NaN();
    records[4].residualMM = records[4].time.rms = 0;
    records[5].time.valid = false;
    auto result = compute(records);
    for (const auto& key : {std::pair{"cutflow", "spatial_plus_free_rms"},
                          std::pair{"distance_free_rms", "residual_le_300_mm"},
                          std::pair{"spatial_free_rms", "rms_le_1.5"}}) {
        const auto* point = find(result, key.first, key.second);
        CHECK(point);
        if (point)
           for (int level = 0; level < 2; ++level)
               for (int side = 0; side < 3; ++side)
                   expectCounts(point->counts[level][side], 2, 0, {1, 0, 1}, __LINE__);
    }
    records[3].time.rms = std::numeric_limits<double>::infinity();
    CHECK(find(compute(records), "cutflow", "spatial_plus_free_rms")->counts[0][0].selected == 2);

    CHECK(parse({"efficiency", "--free-rms", "1.625", "--distance-mm", "312.25"}));
    result = compute(records);
    CHECK(find(result, "distance_free_rms", "residual_le_312.25_mm"));
    CHECK(find(result, "spatial_free_rms", "rms_le_1.625"));
    // Off-grid requested values appear exactly once and scans remain nested.
    for (const auto& scan : result.scans) {
        long long previous = result.reference[0];
        int requested = 0;
        for (const auto& point : result.points) {
           if (point.selection.scan != scan.scan || !point.selection.configured) continue;
           CHECK(point.counts[0][0].selected <= previous);
           previous = point.counts[0][0].selected;
           if ((scan.scan == "distance_free_rms" && point.selection.cut == 312.25) ||
               (scan.scan == "spatial_free_rms" && point.selection.cut == 1.625)) ++requested;
        }
        if (scan.scan == "distance_free_rms" || scan.scan == "spatial_free_rms")
           CHECK(requested == 1);
    }
    CHECK(parse({"efficiency", "--free-rms", "0", "--distance-mm", "0"}));
    result = compute(records);
    const auto* zero = find(result, "cutflow", "spatial_plus_free_rms");
    CHECK(zero);
    if (zero) expectCounts(zero->counts[0][0], 1, 0, {0, 0, 1}, __LINE__);
    selectionOptions = SelectionOptions{};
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
    const auto base = fs::temp_directory_path() /
        ("s234_failure_composition_" + std::to_string(getpid()));
    fs::create_directories(base);
    selectionOptions = SelectionOptions{};
    selectionOptions.outputDir = base.string();
    selectionOptions.distanceMM = 300;
    selectionOptions.freeRMS = 1.5;
    slotDiagnostics.clear();
    slotDiagnostics.resize(2);
    auto records = population();
    int nominalIndex = 0;
    for (std::size_t i = 0; i < records.size(); ++i) {
        records[i].time.valid = true;
        records[i].time.rms = i == 1 ? 2 : 1;
        // As selectS234 does: nominal (d <= 100 mm) valid candidates get an index.
        if (records[i].quality == CandidateQuality::valid &&
            records[i].residualMM <= NOMINAL_S234_DISTANCE_MM)
            records[i].candidateIndex = nominalIndex++;
        slotDiagnostics[i % 2].s234.push_back(std::move(records[i]));
    }
    // Called by aggregateDiagnostics before slotDiagnostics is cleared.
    aggregateDiagnostics();
    CHECK(slotDiagnostics.empty());
    for (const char* level : COMPOSITION_LEVEL_NAMES)
        for (const char* side : RESPONSE_SIDE_NAMES)
            CHECK(fs::file_size(plotPath("S234_failureComposition_" + std::string(level) +
                                         "_" + side + ".pdf")) > 0);
    CHECK(fs::file_size(plotPath("S234_failureComposition.txt")) > 0);
    CHECK(fs::file_size(plotPath("S234_failureComposition_availability.csv")) > 0);
    CHECK(fs::file_size(plotPath("S234_timingByS1Outcome.csv")) > 0);
    CHECK(fs::file_size(plotPath("S234_timingByS1Outcome.txt")) > 0);
    CHECK(fs::file_size(plotPath("S234_timingByS1Outcome.root")) > 0);
    CHECK(fs::file_size(plotPath("S234_timingByS1Outcome_cutflow_free_slope_rms.pdf")) > 0);
    CHECK(fs::file_size(plotPath("S234_timingByS1Outcome_legacy_residual_mm_delta_rms.pdf")) > 0);

    std::ifstream csv(plotPath("S234_failureComposition.csv"));
    std::string row;
    std::getline(csv, row);
    CHECK(columns(row).size() == 41);
    int rows = 0, noneRows = 0;
    while (std::getline(csv, row)) {
        const auto c = columns(row);
        CHECK(c.size() == 41);
        if (c.size() != 41) continue;
        ++rows;
        if (c[6] == "0") {
            CHECK(c[11] == "NA" && c[17] == "NA");
            continue;
        }
        const long long failed = std::stoll(c[13]);
        CHECK(std::stoll(c[14]) + std::stoll(c[15]) + std::stoll(c[16]) == failed);
        CHECK(std::stoll(c[11]) == std::stoll(c[12]) + failed);
        double sumRates = 0;
        for (int k = 0; k < 3; ++k) {
            if (std::stoll(c[11]) == 0) {
                CHECK(c[32 + 3 * k] == "NA");
                continue;
            }
            const double rate = std::stod(c[32 + 3 * k]);
            CHECK(std::fabs(rate - std::stoll(c[14 + k]) / std::stod(c[11])) < 1e-15);
            CHECK(std::stod(c[33 + 3 * k]) <= rate && std::stod(c[34 + 3 * k]) >= rate);
            sumRates += rate;
        }
        if (std::stoll(c[11]) > 0) CHECK(std::fabs(sumRates - std::stod(c[26])) < 1e-15);
        if (failed == 0) CHECK(c[17] == "NA" && c[20] == "NA" && c[23] == "NA");
        if (c[0] == "cutflow" && c[2] == "none" && c[8] == "combined_OR") {
            ++noneRows;
            CHECK(std::stoll(c[10]) == (c[7] == "candidate" ? 6 : 4));
            if (c[7] == "candidate") {
                CHECK(std::stod(c[20]) == 0.5);
                CHECK(std::fabs(std::stod(c[26]) - 4.0 / 6) < 1e-15);
            }
        }
    }
    CHECK(noneRows == 2);
    TFile root(plotPath("S234_failureComposition.root").c_str());
    auto* tree = root.Get<TTree>("failureComposition");
    CHECK(tree && tree->GetEntries() == rows);
    CHECK(tree && tree->GetBranch("rate") && tree->GetBranch("rateLow") && tree->GetBranch("rateHigh"));
    auto* availability = root.Get<TTree>("scanAvailability");
    CHECK(availability && availability->GetEntries() == 7);
    auto* reference = root.Get<TTree>("reference");
    CHECK(reference && reference->GetEntries() == 1);
    auto* graph = root.Get<TGraphAsymmErrors>(
        "frac_noTimeCompatibleS1_legacy_residual_mm_event_combined_OR");
    CHECK(graph && graph->GetN() == 11);
    if (graph && graph->GetN() > 0) CHECK(graph->GetPointY(0) == 0.0);
    for (const char* scan : {"distance_free_rms", "spatial_free_rms"})
        for (const char* level : COMPOSITION_LEVEL_NAMES)
            for (const char* side : RESPONSE_SIDE_NAMES) {
                const std::string tag = std::string(scan) + "_" + level + "_" + side;
                for (const char* prefix : {"frac_noS1_", "rate_noS1_", "inefficiency_", "retention_"}) {
                    auto* joint = root.Get<TGraphAsymmErrors>((prefix + tag).c_str());
                    CHECK(joint && joint->GetN() > 0);
                }
            }
    auto* rate = root.Get<TGraphAsymmErrors>("rate_noTimeCompatibleS1_cutflow_candidate_combined_OR");
    CHECK(rate && rate->GetN() == 3);
    if (rate && rate->GetN() == 3) {
        CHECK(std::fabs(rate->GetPointY(0) - 2.0 / 6) < 1e-15);
        CHECK(rate->GetPointY(2) == 1.0 / 4);
        const auto cp = fractionCP(1, 4);
        CHECK(std::fabs(rate->GetErrorYlow(2) - (cp.value - cp.low)) < 1e-15);
        CHECK(std::fabs(rate->GetErrorYhigh(2) - (cp.high - cp.value)) < 1e-15);
    }
    root.Close();
    TFile timingRoot(plotPath("S234_timingByS1Outcome.root").c_str());
    auto* timingTree = timingRoot.Get<TTree>("timingByS1Outcome");
    CHECK(timingTree && timingTree->GetEntries() > 0);
    if (timingTree) {
        for (const char* branch : {"scan", "selection", "definition", "category",
             "selectedCandidates", "noTimeCompatibleS1", "s1TrackPass", "metric",
             "validTiming", "q25", "median", "q75"})
            CHECK(timingTree->GetBranch(branch));
        Long64_t noTime = 0, pass = 0;
        std::string* scanName = nullptr;
        std::string* selectionName = nullptr;
        std::string* categoryName = nullptr;
        timingTree->SetBranchAddress("scan", &scanName);
        timingTree->SetBranchAddress("selection", &selectionName);
        timingTree->SetBranchAddress("category", &categoryName);
        timingTree->SetBranchAddress("noTimeCompatibleS1", &noTime);
        timingTree->SetBranchAddress("s1TrackPass", &pass);
        bool foundBaselineNoTime = false, foundBaselinePass = false;
        for (Long64_t row = 0; row < timingTree->GetEntries(); ++row) {
            timingTree->GetEntry(row);
            if (!scanName || !selectionName || *scanName != "cutflow" ||
                *selectionName != "none") continue;
            foundBaselineNoTime = foundBaselineNoTime ||
                (categoryName && *categoryName == "no_time_compatible_s1" && noTime > 0);
            foundBaselinePass = foundBaselinePass ||
                (categoryName && *categoryName == "s1_track_pass" && pass > 0);
        }
        CHECK(foundBaselineNoTime && foundBaselinePass);
        timingTree->ResetBranchAddresses();
        delete scanName;
        delete selectionName;
        delete categoryName;
    }
    timingRoot.Close();

    // Zero-failure population: no fabricated composition points.
    selectionOptions = SelectionOptions{};
    selectionOptions.outputDir = base.string();
    slotDiagnostics.resize(1);
    slotDiagnostics[0].s234.push_back(record(5, 0, 1, 1, 1, 1, 50, 50));
    writeS234FailureComposition();
    TFile zero(plotPath("S234_failureComposition.root").c_str());
    auto* noS1 = zero.Get<TGraphAsymmErrors>("frac_noS1_cutflow_candidate_combined_OR");
    auto* ineff = zero.Get<TGraphAsymmErrors>("inefficiency_cutflow_candidate_combined_OR");
    CHECK(noS1 && noS1->GetN() == 0);
    CHECK(ineff && ineff->GetN() == 1 && ineff->GetPointY(0) == 0.0);
    auto* zeroRate = zero.Get<TGraphAsymmErrors>("rate_noS1_cutflow_candidate_combined_OR");
    CHECK(zeroRate && zeroRate->GetN() == 1 && zeroRate->GetPointY(0) == 0.0);
    zero.Close();
    slotDiagnostics.clear();
    selectionOptions = SelectionOptions{};
    fs::remove_all(base);
}
} // namespace

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    gErrorIgnoreLevel = kWarning;
    initializeThresholds();
    testSideClassification();
    testCompositionCounts();
    testTimingOutcomes();
    testZeroFailures();
    testConfiguredCutflowAndWeighted();
    testJointCutsAndArguments();
    testOutputs();
    if (failures) {
        std::cerr << failures << " failure-composition check(s) failed\n";
        return 1;
    }
    std::cout << "All S234 failure-composition checks passed\n";
}
