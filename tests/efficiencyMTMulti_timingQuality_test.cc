// Synthetic, data-free checks of S234 timing distributions across trkQual cuts.
// g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
//   tests/efficiencyMTMulti_timingQuality_test.cc $(root-config --libs) \
//   -lROOTDataFrame -o /tmp/efficiency_timing_quality_test && \
//   /tmp/efficiency_timing_quality_test
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"
#include <unistd.h>

namespace {
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

CandidateDiagnostic diagnostic(int event, double residual, double chi2, bool weightedValid,
                               int compatibleS1, long long s1Coincidences,
                               bool timingValid, bool fixedValid, double rms, double inverseBeta)
{
    CandidateDiagnostic record{};
    record.run = 1;
    record.subrun = 1;
    record.event = event;
    record.candidateIndex = -1;
    record.quality = CandidateQuality::valid;
    record.residualMM = residual;
    record.weightedStatus = weightedValid ? SpatialFitStatus::valid :
                                            SpatialFitStatus::noConvergence;
    record.weightedChi2NDoF = chi2;
    record.response.timeCompatibleS1 = compatibleS1;
    record.response.s1Coincidences = s1Coincidences;
    record.response.side0 = -1;
    record.response.side1 = -1;
    record.time.valid = timingValid;
    record.time.fixedSpeedValid = fixedValid;
    if (timingValid) {
        record.time.rms = rms;
        record.time.slowness = inverseBeta / SPEED_OF_LIGHT_MM_PER_NS;
        if (fixedValid) {
            record.time.fixedSpeedBestRMS = rms + 0.5;
            record.time.deltaRMS = 0.5;
        }
    }
    return record;
}

const S234TimingQualitySelection* selection(const S234TimingQualityFamily& family,
                                            const std::string& name)
{
    for (const auto& item : family.selections)
        if (item.name == name) return &item;
    return nullptr;
}

std::vector<std::string> csvColumns(const std::string& row)
{
    std::istringstream input(row);
    std::vector<std::string> result;
    std::string value;
    while (std::getline(input, value, ',')) result.push_back(value);
    return result;
}

std::vector<CandidateDiagnostic> population()
{
    std::vector<CandidateDiagnostic> records;
    records.push_back(diagnostic(1, 10, 0.5, true, 1, 1, true, true, 1, 1));
    records.push_back(diagnostic(2, 20, 0.2, false, 0, 0, false, false, 0, 0));
    records.push_back(diagnostic(2, 100, 1, true, 0, 2, true, false, 3, 0));
    records.push_back(diagnostic(3, 500, 1000, true, 1, 1, true, true, 16, -12));
    records.push_back(diagnostic(4, 501, 2000, true, 0, 1, true, false, 20, 12));
    auto ambiguous = diagnostic(5, 1, 0, true, 1, 1, true, true, 1, 1);
    ambiguous.quality = CandidateQuality::ambiguous;
    records.push_back(std::move(ambiguous));
    return records;
}

void testSelectionsAndPartitions(const std::vector<CandidateDiagnostic>& records)
{
    std::vector<const CandidateDiagnostic*> pointers;
    for (const auto& record : records) pointers.push_back(&record);
    const auto result = computeS234TimingQualityDiagnostics(pointers, true);
    CHECK(result.referenceCandidates == 5);
    CHECK(result.referenceEvents == 4);

    const auto& weighted = result.families[0];
    const auto& legacy = result.families[1];
    const auto* noCut = selection(weighted, "no_trkqual_cut");
    const auto* boundary = selection(weighted, "chi2ndof_le_0.5");
    const auto* inclusive = selection(weighted, "chi2ndof_le_1");
    const auto* upper = selection(weighted, "chi2ndof_le_1000");
    CHECK(noCut && boundary && inclusive && upper);
    if (noCut && boundary && inclusive && upper) {
        CHECK(noCut->groups[0].candidates == 2 && noCut->groups[1].candidates == 3);
        CHECK(noCut->groups[0].events.size() == 2 && noCut->groups[1].events.size() == 2);
        CHECK(noCut->groups[1].noReconstructedS1 == 1);
        CHECK(boundary->groups[0].candidates == 1 && boundary->groups[1].candidates == 0);
        CHECK(inclusive->groups[1].candidates == 1);
        CHECK(upper->groups[0].candidates + upper->groups[1].candidates == 3);
        CHECK(boundary->groups[0].candidates <= inclusive->groups[0].candidates);
        CHECK(inclusive->groups[1].candidates <= upper->groups[1].candidates);
        CHECK(noCut->groups[0].values[0].size() == 2);
        CHECK(noCut->groups[1].values[0].size() == 2);
        CHECK(noCut->groups[0].values[1].size() == 2);
        CHECK(noCut->groups[0].values[2].size() == 2);
        CHECK(noCut->groups[0].values[3].size() == 2);
        CHECK(noCut->groups[0].values[3][1] == -12);
        CHECK(noCut->groups[1].values[1].empty());
        CHECK(noCut->groups[1].values[2].empty());
    }

    const auto* distanceBoundary = selection(legacy, "residual_le_10_mm");
    const auto* distanceUpper = selection(legacy, "residual_le_500_mm");
    CHECK(distanceBoundary && distanceUpper);
    if (distanceBoundary && distanceUpper) {
        CHECK(distanceBoundary->groups[0].candidates == 1);
        CHECK(distanceUpper->groups[0].candidates + distanceUpper->groups[1].candidates == 4);
    }

    const auto unavailable = computeS234TimingQualityDiagnostics(pointers, false);
    CHECK(!unavailable.families[0].available);
    CHECK(unavailable.families[0].note.find("UNAVAILABLE") != std::string::npos);
    const auto* unavailableCut = selection(unavailable.families[0], "chi2ndof_le_0.5");
    const auto* availableReference = selection(unavailable.families[0], "no_trkqual_cut");
    CHECK(unavailableCut && !unavailableCut->available);
    CHECK(availableReference && availableReference->available);
    CHECK(selection(unavailable.families[1], "residual_le_10_mm")->available);
}

void testInvalidMetrics()
{
    auto record = diagnostic(1, 10, 0.5, true, 2, 3, true, true, 1, 1);
    record.time.rms = std::numeric_limits<double>::quiet_NaN();
    record.time.fixedSpeedBestRMS = std::numeric_limits<double>::infinity();
    record.time.deltaRMS = std::numeric_limits<double>::quiet_NaN();
    record.time.slowness = std::numeric_limits<double>::infinity();
    const auto result = computeS234TimingQualityDiagnostics({nullptr, &record}, true);
    const auto* noCut = selection(result.families[0], "no_trkqual_cut");
    CHECK(result.referenceCandidates == 1 && result.referenceEvents == 1);
    CHECK(noCut && noCut->groups[0].candidates == 1 && noCut->groups[1].candidates == 0);
    if (noCut) {
        for (const auto& values : noCut->groups[0].values) CHECK(values.empty());
    }
}

void testOutputs(std::vector<CandidateDiagnostic>& records, bool weightedConfigured)
{
    namespace fs = std::filesystem;
    const fs::path directory = fs::temp_directory_path() /
        ("s234_timing_quality_" + std::to_string(getpid()) +
         (weightedConfigured ? "_weighted" : "_legacy"));
    fs::create_directories(directory);
    selectionOptions = SelectionOptions{};
    selectionOptions.outputDir = directory.string();
    if (weightedConfigured) {
        selectionOptions.s2LongAxis = Axis{1, 0, 0};
        selectionOptions.s3LongAxis = Axis{1, 0, 0};
        selectionOptions.s4LongAxis = Axis{1, 0, 0};
    }
    slotDiagnostics.clear();
    slotDiagnostics.resize(1);
    slotDiagnostics[0].s234 = std::move(records);
    writeS234TimingQualitySlices();

    TFile root(plotPath("S234_timingQualityByTrkQual.root").c_str());
    auto* counts = root.Get<TTree>("timingQualityCounts");
    auto* availability = root.Get<TTree>("timingQualityFamilyAvailability");
    auto* empty = root.Get<TH1D>(
        "h_legacy_s3_residual_mm_1_no_time_compatible_s1_free_rms");
    CHECK(counts && counts->GetEntries() == 176);
    CHECK(availability && availability->GetEntries() == 2);
    CHECK(empty && empty->GetEntries() == 0);
    auto* normalizedEmpty = root.Get<TH1D>(
        "h_legacy_s3_residual_mm_1_no_time_compatible_s1_free_rms_unitArea");
    CHECK(normalizedEmpty && normalizedEmpty->Integral(0, normalizedEmpty->GetNbinsX() + 1) == 0);
    for (const std::string family : {"legacy_s3_residual_mm", "weighted_spatial_chi2_ndof"}) {
        for (const auto& metric : s234TimingQualityMetrics()) {
            for (const std::string group : {"has_time_compatible_s1", "no_time_compatible_s1"}) {
                const std::string name = "h_" + family + "_0_" + group + "_" + metric.name;
                auto* raw = root.Get<TH1D>(name.c_str());
                auto* normalized = root.Get<TH1D>((name + "_unitArea").c_str());
                CHECK(raw && normalized);
                if (!raw || !normalized) continue;
                const double denominator = raw->GetEntries();
                CHECK(std::abs(normalized->Integral(0, normalized->GetNbinsX() + 1) -
                               (denominator ? 1.0 : 0.0)) < 1e-12);
                for (int bin = 0; bin <= raw->GetNbinsX() + 1; ++bin)
                    CHECK(std::abs(normalized->GetBinContent(bin) -
                        (denominator ? raw->GetBinContent(bin) / denominator : 0.0)) < 1e-12);
            }
        }
    }
    CHECK((root.Get<TH1D>(
        "h_weighted_spatial_chi2_ndof_1_has_time_compatible_s1_free_rms") != nullptr) ==
        weightedConfigured);
    if (counts) {
        Long64_t candidates = 0, entries = 0, underflow = 0, overflow = 0, denominator = 0;
        std::string family, selectionName, group, metric;
        auto* familyPtr = &family;
        auto* selectionPtr = &selectionName;
        auto* groupPtr = &group;
        auto* metricPtr = &metric;
        counts->SetBranchAddress("family", &familyPtr);
        counts->SetBranchAddress("selection", &selectionPtr);
        counts->SetBranchAddress("s1Group", &groupPtr);
        counts->SetBranchAddress("metric", &metricPtr);
        counts->SetBranchAddress("candidates", &candidates);
        counts->SetBranchAddress("entries", &entries);
        counts->SetBranchAddress("underflow", &underflow);
        counts->SetBranchAddress("overflow", &overflow);
        counts->SetBranchAddress("normalizationDenominator", &denominator);
        bool foundFlows = false, foundSignedFlow = false;
        for (Long64_t row = 0; row < counts->GetEntries(); ++row) {
            counts->GetEntry(row);
            CHECK(denominator == entries);
            if (family == "legacy_s3_residual_mm" && selectionName == "no_trkqual_cut" &&
                group == "has_time_compatible_s1" && metric == "free_rms") {
                CHECK(candidates == 2 && entries == 2 && overflow == 1 && underflow == 0);
                foundFlows = true;
            }
            if (family == "legacy_s3_residual_mm" && selectionName == "no_trkqual_cut" &&
                group == "has_time_compatible_s1" && metric == "inverse_beta_eff") {
                CHECK(entries == 2 && underflow == 1 && overflow == 0);
                foundSignedFlow = true;
            }
        }
        CHECK(foundFlows && foundSignedFlow);
        counts->ResetBranchAddresses();
    }
    root.Close();

    std::ifstream csv(plotPath("S234_timingQualityByTrkQual.csv"));
    std::string row;
    std::getline(csv, row);
    bool foundNoS1 = false, foundWeightedCut = false;
    while (std::getline(csv, row)) {
        const auto columns = csvColumns(row);
        CHECK(columns.size() == 21);
        if (columns.size() != 21) continue;
        CHECK(columns[20] == columns[13]);
        if (columns[0] == "weighted_spatial_chi2_ndof" &&
            columns[1] == "chi2ndof_le_0.5" && columns[7] == "free_rms" &&
            columns[6] == "has_time_compatible_s1") {
            const std::string available = weightedConfigured ? "1" : "0";
            CHECK(columns[4] == available && columns[5] == available);
            CHECK(columns[8] == (weightedConfigured ? "1" : "-1"));
            foundWeightedCut = true;
        }
        if (columns[0] == "legacy_s3_residual_mm" &&
            columns[1] == "no_trkqual_cut" &&
            columns[6] == "no_time_compatible_s1" && columns[7] == "free_rms") {
            CHECK(columns[8] == "3" && columns[9] == "2" && columns[10] == "1");
            CHECK(columns[11] == "2" && columns[12] == "1");
            CHECK(columns[13] == "2" && columns[14] == "1");
            foundNoS1 = true;
        }
    }
    CHECK(foundWeightedCut && foundNoS1);
    std::ifstream notes(plotPath("S234_timingQualityByTrkQual.txt"));
    const std::string noteText((std::istreambuf_iterator<char>(notes)),
                               std::istreambuf_iterator<char>());
    CHECK((noteText.find("UNAVAILABLE") != std::string::npos) == !weightedConfigured);
    CHECK(noteText.find("Counts are candidates") != std::string::npos);
    CHECK(noteText.find("candidates=2 distinct_events=2 no_reconstructed_s1=0 valid_timing=2 "
        "invalid_timing=0 entries=2 invalid_metric=0 underflow=0 overflow=1 "
        "normalization_denominator=2") != std::string::npos);
    CHECK(fs::file_size(plotPath("S234_timingQuality_legacy_s3_residual_mm_no_trkqual_cut_free_rms.pdf")) > 0);
    for (const std::string family : {"legacy_s3_residual_mm", "weighted_spatial_chi2_ndof"}) {
        for (const auto& metric : s234TimingQualityMetrics()) {
            for (const std::string suffix : {"_raw_multipanel", "_unitArea_multipanel",
                                             "_allSelections_raw", "_allSelections_unitArea"}) {
                CHECK(fs::file_size(plotPath("S234_timingQuality_" + family + "_" +
                                            metric.name + suffix + ".pdf")) > 0);
            }
        }
    }
    slotDiagnostics.clear();
    fs::remove_all(directory);
}
} // namespace

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    initializeThresholds();
    auto records = population();
    testSelectionsAndPartitions(records);
    testInvalidMetrics();
    testOutputs(records, false);
    records = population();
    testOutputs(records, true);
    if (failures) return 1;
    std::cout << "All S234 timing-quality checks passed\n";
}
