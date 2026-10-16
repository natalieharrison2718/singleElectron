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
    CHECK(modeS234NoCut.totalCandidates == 7);
    CHECK(modeS234DistanceLT100.totalCandidates == 4);
    CHECK(modeS234Selected.totalCandidates == 7);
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
        for (const char* name : {"spatialFitStatus", "spatialFitStatusText",
             "spatialFitValid", "spatialFitConverged", "spatialChi2", "spatialNDoF",
             "spatialChi2NDoF", "spatialLineAnchor", "spatialLineDirection",
             "spatialProjection"})
            CHECK(tree->GetBranch(name));
    }
    CHECK(root.Get<TNamed>("spatialFitAssumptions"));
    std::ifstream candidateCSV(plotPath("S234_timingCandidates.csv"));
    std::string candidateRow;
    std::getline(candidateCSV, candidateRow);
    CHECK(candidateRow.find("spatialChi2NDoF") != std::string::npos);
    CHECK(candidateRow.find("sigmaLongMM") != std::string::npos);
    int candidateRows = 0;
    while (std::getline(candidateCSV, candidateRow)) ++candidateRows;
    CHECK(candidateRows == 7);
    candidateCSV.close();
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
    writeS234VetoVsTrackQuality8PE();
    TFile consolidated(plotPath("S234_vetoVsTrackQuality_8PE.root").c_str());
    CHECK(consolidated.Get<TTree>("vetoVsTrackQuality"));
    CHECK(consolidated.Get<TGraphAsymmErrors>(
        "vetoEfficiency_distance_mm_combined_OR"));
    CHECK(consolidated.Get<TGraph>("referenceRetention_free_timing_RMS"));
    auto* consolidatedTree = consolidated.Get<TTree>("vetoVsTrackQuality");
    CHECK(consolidatedTree && consolidatedTree->GetEntries() == 99);
    consolidated.Close();
    std::ifstream consolidatedCSV(plotPath("S234_vetoVsTrackQuality_8PE.csv"));
    std::getline(consolidatedCSV, row);
    CHECK(row.find("efficiency_cp68_lower") != std::string::npos);
    CHECK(row.find("retained_fraction") != std::string::npos);
    int consolidatedRows = 0;
    while (std::getline(consolidatedCSV, row)) ++consolidatedRows;
    CHECK(consolidatedRows == 99);
    CHECK(fs::file_size(plotPath("S234_vetoVsTrackQuality_8PE.pdf")) > 0);
    CHECK(fs::file_size(plotPath("S234_vetoVsTrackQuality_8PE.txt")) > 0);
    root.Close();

    TH1D nominalMultiplicity("testNominalMultiplicity", "", 5, -0.5, 4.5);
    TH1D referenceMultiplicity("testReferenceMultiplicity", "", 5, -0.5, 4.5);
    TH1D strictMultiplicity("testStrictMultiplicity", "", 5, -0.5, 4.5);
    TH1D selectedMultiplicity("testSelectedMultiplicity", "", 5, -0.5, 4.5);
    modeS234.tracksPerEvent = &nominalMultiplicity;
    modeS234NoCut.tracksPerEvent = &referenceMultiplicity;
    modeS234DistanceLT100.tracksPerEvent = &strictMultiplicity;
    modeS234Selected.tracksPerEvent = &selectedMultiplicity;
    std::vector<CandidateDiagnostic> appended = slotDiagnostics.empty()
        ? std::vector<CandidateDiagnostic>{} : slotDiagnostics.front().s234;
    // slotDiagnostics are cleared after aggregation; exercise the per-event
    // range helper with mixed valid/invalid records and a zero-candidate event.
    appended.resize(3);
    appended[0].quality = CandidateQuality::valid;
    appended[0].candidateIndex = 0;
    appended[0].residualMM = 100.0;
    appended[1].quality = CandidateQuality::valid;
    appended[1].candidateIndex = -1;
    appended[1].residualMM = 99.0;
    appended[2].quality = CandidateQuality::ambiguous;
    appended[2].candidateIndex = -1;
    auto eventCounts = countS234EventCandidates(appended, 0);
    CHECK(eventCounts.nominal == 1 && eventCounts.reference == 2 &&
          eventCounts.strict == 1 && eventCounts.selected == 2);
    fillS234EventMultiplicities(eventCounts);
    eventCounts = countS234EventCandidates(appended, appended.size());
    CHECK(eventCounts.nominal == 0 && eventCounts.reference == 0 &&
          eventCounts.strict == 0 && eventCounts.selected == 0);
    fillS234EventMultiplicities(eventCounts);
    CHECK(nominalMultiplicity.GetEntries() == 2);
    CHECK(nominalMultiplicity.GetBinContent(nominalMultiplicity.FindBin(0)) == 1);
    CHECK(referenceMultiplicity.GetBinContent(referenceMultiplicity.FindBin(0)) == 1);
    CHECK(strictMultiplicity.GetBinContent(strictMultiplicity.FindBin(0)) == 1);
    CHECK(selectedMultiplicity.GetBinContent(selectedMultiplicity.FindBin(0)) == 1);

    // Empty reference must produce summaries without filling NaN histogram entries.
    s234Stability = S234Stability{};
    writeS234TimingComparison();
    writeS234VetoVsTrackQuality8PE();
    TFile empty(plotPath("S234_timingComparison.root").c_str());
    CHECK(empty.Get<TTree>("timingCandidates")->GetEntries() == 0);
    CHECK(empty.Get<TH2D>("hS234FixedRMSVsResidual")->GetEntries() == 0);
    empty.Close();
    TFile emptyScans(plotPath("S234_vetoVsTrackQuality_8PE.root").c_str());
    auto* emptyTree = emptyScans.Get<TTree>("vetoVsTrackQuality");
    CHECK(emptyTree && emptyTree->GetEntries() == 99);
    emptyScans.Close();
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
