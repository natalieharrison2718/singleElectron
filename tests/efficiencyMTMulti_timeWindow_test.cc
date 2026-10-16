// Synthetic include-source test; see README for the ROOT/CLHEP build command.
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"
#include <unistd.h>

namespace {
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

Candidate candidate()
{
    return {{0}, {1}, {2}, 100, 120};
}

Hits hits(double residual, float s1Time, bool includeS1 = true)
{
    Hits result(3);
    for (int i = 0; i < 3; ++i) {
        result[i].sectorType = i + 2;
        result[i].time = 100 + 10 * i;
        result[i].pos = XYZVectorF((i - 1) * 1000, i == 1 ? residual : 0, 0);
    }
    if (includeS1) {
        mu2e::CrvHitInfoReco s1;
        s1.sectorType = 1;
        s1.time = s1Time;
        s1.sidePEsPerLayer.fill(100);
        result.push_back(s1);
    }
    return result;
}

CandidateResponse legacy(const Candidate& c, const std::vector<S1CachedHit>& cache)
{
    CandidateResponse response;
    response.s1Coincidences = cache.size();
    for (const auto& h : cache) {
        if (!std::isfinite(h.time) || !std::isfinite(c.tMin) || !std::isfinite(c.tMax)) continue;
        if (std::fabs(h.time - c.tMin) > MAX_TIME_DIFF_S1 ||
            std::fabs(h.time - c.tMax) > MAX_TIME_DIFF_S1) continue;
        ++response.timeCompatibleS1;
        response.side0 = std::max(response.side0, h.limitSide0);
        response.side1 = std::max(response.side1, h.limitSide1);
        for (int j = 0; j < 2 * N_LAYERS; ++j)
            response.layerSide[j] = std::max(response.layerSide[j], h.layerSide[j]);
    }
    return response;
}

void checkInvalidTiming(const Candidate& c, const std::vector<S1CachedHit>& cache)
{
    const auto nearest = nearestS1Timing(c, cache);
    CHECK(!nearest.valid && nearest.cacheIndex == -1);
    for (double value : {nearest.time, nearest.dtMin, nearest.dtMax, nearest.absDtMin,
                         nearest.absDtMax, nearest.midpointOffset, nearest.requiredWindow})
        CHECK(std::isnan(value));
    CandidateDiagnostic record{};
    record.response = evaluateCandidate(c, cache);
    record.nearestS1 = nearest;
    record.windowResponses = s1WindowResponses(c, cache);
    CHECK(record.response.timeCompatibleS1 == 0);
    S234WindowPopulation counts;
    counts.add(record);
    CHECK(counts.failing == 1 && counts.valid == 0);
    for (const auto recovered : counts.recovered) CHECK(recovered == 0);
}

void testMath()
{
    auto c = candidate();
    auto cache = buildS1Cache(hits(0, 130));
    auto nearest = nearestS1Timing(c, cache);
    CHECK(nearest.valid && nearest.candidateTimeFinite && nearest.hasFiniteS1);
    CHECK(nearest.requiredWindow == 30 && nearest.dtMin == 30 && nearest.dtMax == 10);
    CHECK(nearest.absDtMin == 30 && nearest.absDtMax == 10 && nearest.midpointOffset == 20);
    for (float window : {20.0f, 30.0f}) {
        const bool compatible = withinTimeWindow(130, c.tMin, window) &&
                                withinTimeWindow(130, c.tMax, window);
        CHECK(compatible == (nearest.requiredWindow <= window));
        CHECK(compatible == (window == 30));
    }
    CHECK(withinTimeWindow(130, c.tMin, 30) && withinTimeWindow(130, c.tMax, 30));
    CHECK(!withinTimeWindow(std::nextafter(130.0f, 200.0f), c.tMin, 30));
    cache.push_back(cache[0]);
    cache[1].time = 90;
    nearest = nearestS1Timing(c, cache);
    CHECK(nearest.cacheIndex == 0 && nearest.time == 130);
    std::swap(cache[0], cache[1]);
    nearest = nearestS1Timing(c, cache);
    CHECK(nearest.cacheIndex == 0 && nearest.time == 90 && nearest.midpointOffset == -20);
    CHECK(nearest.dtMin == -10 && nearest.dtMax == -30);
    CHECK(!nearestS1Timing(c, {}).valid && !nearestS1Timing(c, {}).hasS1);
    checkInvalidTiming(c, {});
    cache[0].time = std::numeric_limits<float>::quiet_NaN();
    cache.resize(1);
    nearest = nearestS1Timing(c, cache);
    CHECK(nearest.hasS1 && !nearest.hasFiniteS1 && !nearest.valid && nearest.cacheIndex == -1);
    checkInvalidTiming(c, cache);
    cache[0].time = std::numeric_limits<float>::infinity();
    checkInvalidTiming(c, cache);
    cache[0].time = 130;
    c.tMin = std::numeric_limits<float>::infinity();
    nearest = nearestS1Timing(c, cache);
    CHECK(!nearest.candidateTimeFinite && nearest.hasFiniteS1 && !nearest.valid);
    checkInvalidTiming(c, cache);
    c.tMin = std::numeric_limits<float>::quiet_NaN();
    CHECK(!nearestS1Timing(c, cache).valid);
    checkInvalidTiming(c, cache);

    c = candidate();
    cache = buildS1Cache(hits(0, 180));
    cache[0].limitSide0 = cache[0].limitSide1 = 0;
    cache.push_back(cache[0]);
    cache[1].time = 220;
    cache[1].limitSide1 = MIN_PE_THRESHOLD;
    const auto windows = s1WindowResponses(c, cache);
    CHECK(nearestS1Timing(c, cache).time == 180);
    CHECK(windows[3].timeCompatibleS1 == 1);
    CHECK(windows[4].timeCompatibleS1 == 2);
    CandidateDiagnostic noPE{};
    noPE.response = evaluateCandidate(c, cache);
    noPE.nearestS1 = nearestS1Timing(c, cache);
    noPE.windowResponses = windows;
    S234WindowPopulation noPECounts;
    noPECounts.add(noPE);
    CHECK(noPECounts.recovered[3] == 1);

    // Float subtraction can round a slightly larger double difference to 50.
    c.tMin = -1e-6f;
    c.tMax = 0;
    cache = buildS1Cache(hits(0, 50));
    CHECK(nearestS1Timing(c, cache).requiredWindow > MAX_TIME_DIFF_S1);
    CHECK(legacy(c, cache).timeCompatibleS1 == 1);
    CHECK(evaluateCandidate(c, cache).timeCompatibleS1 == 1);
    CHECK(s1WindowResponses(c, cache)[0].timeCompatibleS1 == 1);
    cache[0].time = std::nextafter(50.0f, std::numeric_limits<float>::infinity());
    CandidateDiagnostic roundingFailure{};
    roundingFailure.response = evaluateCandidate(c, cache);
    roundingFailure.nearestS1 = nearestS1Timing(c, cache);
    roundingFailure.windowResponses = s1WindowResponses(c, cache);
    CHECK(legacy(c, cache).timeCompatibleS1 == 0);
    CHECK(roundingFailure.response.timeCompatibleS1 == 0);
    S234WindowPopulation roundingCounts;
    roundingCounts.add(roundingFailure);
    CHECK(roundingCounts.failing == 1 && roundingCounts.recovered[0] == 0);
    CHECK(roundingCounts.recovered[1] == 1);

    for (float time : {50.0f, 70.0f, 130.0f, 150.0f, 170.0f, 180.0f,
                       std::numeric_limits<float>::quiet_NaN()}) {
        c = candidate();
        cache = buildS1Cache(hits(0, time));
        const auto before = legacy(c, cache);
        (void)nearestS1Timing(c, cache);
        const auto scan = s1WindowResponses(c, cache);
        const auto after = evaluateCandidate(c, cache);
        CHECK(before.timeCompatibleS1 == after.timeCompatibleS1);
        CHECK(before.side0 == after.side0 && before.side1 == after.side1);
        CHECK(before.layerSide == after.layerSide && before.s1Coincidences == after.s1Coincidences);
        CHECK(scan[0].timeCompatibleS1 == before.timeCompatibleS1);
    }
}

void addEvent(int event, Hits eventHits, Candidate c = candidate(), int copies = 1)
{
    const auto cache = buildS1Cache(eventHits);
    auto& records = slotDiagnostics[0].s234;
    const auto offset = records.size();
    const std::vector<Candidate> built(copies, c);
    double distance = 0;
    const auto selected = selectS234(built, eventHits, cache, 11, 22, event, records);
    CHECK(validS234Geometry(c, eventHits, distance));
    CHECK(selected == (distance <= NOMINAL_S234_DISTANCE_MM ? copies : 0));
    for (std::size_t i = offset; i < records.size(); ++i) {
        const auto expected = legacy(c, cache);
        CHECK(records[i].response.timeCompatibleS1 == expected.timeCompatibleS1);
        CHECK(records[i].response.side0 == expected.side0);
        CHECK(records[i].response.side1 == expected.side1);
        CHECK(records[i].response.layerSide == expected.layerSide);
    }
}

void testOutputs()
{
    namespace fs = std::filesystem;
    const fs::path directory = fs::temp_directory_path() /
        ("time_window_test_" + std::to_string(getpid()));
    fs::create_directory(directory);
    selectionOptions = SelectionOptions{};
    selectionOptions.outputDir = directory.string();
    slotDiagnostics.clear();
    slotDiagnostics.resize(1);
    auto eventHits = hits(10, 180);
    mu2e::CrvHitInfoReco other;
    other.sectorType = 9; other.time = 999; other.PEs = 123;
    other.timeStart = 990; other.timeEnd = 1001;
    other.pos = XYZVectorF(7, 8, 9); other.nHits = 12; other.nLayers = 4; other.angle = 0.25;
    other.PEsPerLayer.fill(17); other.sidePEsPerLayer.fill(19);
    eventHits.push_back(other);
    addEvent(1, eventHits, candidate(), 2);
    CHECK(slotDiagnostics[0].s234[0].timingFailureHits ==
          slotDiagnostics[0].s234[1].timingFailureHits);
    addEvent(2, hits(150, 400));
    addEvent(3, hits(10, 0, false));
    addEvent(4, hits(10, std::numeric_limits<float>::quiet_NaN()));
    addEvent(5, hits(10, 510));
    auto invalid = candidate(); invalid.tMin = std::numeric_limits<float>::quiet_NaN();
    addEvent(6, hits(10, 130), invalid);
    addEvent(7, hits(10, 130));
    CHECK(!slotDiagnostics[0].s234.back().timingFailureHits);
    S234WindowPopulation all, nominal;
    for (const auto& record : slotDiagnostics[0].s234) {
        all.add(record);
        if (record.residualMM <= NOMINAL_S234_DISTANCE_MM) nominal.add(record);
    }
    CHECK(all.reference == 8 && all.failing == 7 && all.valid == 4);
    CHECK(nominal.reference == 7 && nominal.failing == 6 && nominal.valid == 3);
    CHECK(all.noS1 == 1 && all.noFiniteS1 == 1 && all.invalidCandidate == 1);
    CHECK(all.beyondScan == 1 && all.requiredOverflow == 2 && nominal.requiredOverflow == 1);
    CHECK(all.recovered[0] == 0 && all.recovered[3] == 2 && all.recovered[6] == 3);
    CHECK(nominal.recovered[6] == 2);
    CHECK(all.midpointOverflow == 1 && all.midpointUnderflow == 0);
    writeS234TimeWindowDiagnostics();

    {
        TFile root(plotPath("S234_nearestS1Timing.root").c_str());
        auto* tree = root.Get<TTree>("nearestS1Candidates");
        CHECK(tree && tree->GetEntries() == 8);
        CHECK(tree && tree->GetBranch("candidateTimeFinite") && tree->GetBranch("requiredWindow"));
        Bool_t currentlyCompatible = false;
        CHECK(tree && tree->GetBranch("currentlyCompatible"));
        tree->SetBranchAddress("currentlyCompatible", &currentlyCompatible);
        tree->GetEntry(7);
        CHECK(currentlyCompatible);
        tree->GetEntry(0);
        CHECK(!currentlyCompatible);
        auto* histogram = root.Get<TH1D>("requiredWindow_all_reference");
        CHECK(histogram && histogram->GetEntries() == 4);
        CHECK(histogram && histogram->GetBinContent(histogram->GetNbinsX() + 1) == 2);
        CHECK(histogram && std::string(histogram->GetTitle()).find("Diagnostics only") !=
              std::string::npos);
        CHECK(histogram && std::string(histogram->GetTitle()).find("not proof of same physical track") !=
              std::string::npos);
    }
    {
        TFile root(plotPath("S234_timeWindowGain.root").c_str());
        auto* tree = root.Get<TTree>("timeWindowGain");
        CHECK(tree && tree->GetEntries() == 2 * 7);
        CHECK(root.Get<TGraph>("combined_OR_all_reference"));
        Long64_t denominator = 0, recovered = 0, overflow = 0;
        Double_t fraction = 0;
        tree->SetBranchAddress("denominator", &denominator);
        tree->SetBranchAddress("combinedORRecovered", &recovered);
        tree->SetBranchAddress("combinedORFraction", &fraction);
        tree->SetBranchAddress("requiredHistogramOverflow", &overflow);
        tree->GetEntry(6);
        CHECK(denominator == 7 && recovered == 3 && overflow == 2);
        CHECK(std::fabs(fraction - 3.0 / 7) < 1e-15);
    }
    {
        TFile root(plotPath("S234_timingFailures.root").c_str());
        auto* tree = root.Get<TTree>("timingFailures");
        auto* coincidences = root.Get<TTree>("coincidences");
        CHECK(tree && tree->GetEntries() == 7);
        CHECK(coincidences && coincidences->GetEntries() == 24);
        Bool_t currentlyCompatible = true;
        tree->SetBranchAddress("currentlyCompatible", &currentlyCompatible);
        tree->GetEntry(0);
        CHECK(!currentlyCompatible);
        Int_t sector = 0, event = 0, index = 0;
        Float_t pe = 0, sidePE[8]{};
        coincidences->SetBranchAddress("sector", &sector);
        coincidences->SetBranchAddress("event", &event);
        coincidences->SetBranchAddress("index", &index);
        coincidences->SetBranchAddress("PE", &pe);
        coincidences->SetBranchAddress("sidePEsPerLayer", sidePE);
        coincidences->GetEntry(4);
        CHECK(sector == 9 && event == 1 && index == 4 && pe == 123 && sidePE[7] == 19);
        Int_t nominalIndex = 0;
        Bool_t nominalFlag = true;
        tree->SetBranchAddress("nominalCandidateIndex", &nominalIndex);
        tree->SetBranchAddress("nominal", &nominalFlag);
        tree->GetEntry(2);
        CHECK(nominalIndex == -1 && !nominalFlag);
    }
    for (const std::string name : {"S234_nearestS1Timing.csv", "S234_timeWindowGain.csv",
             "S234_timingFailures.csv", "S234_timingFailureCoincidences.csv"}) {
        std::ifstream input(plotPath(name));
        CHECK(input.good());
        std::string line;
        std::getline(input, line);
        CHECK(!line.empty());
        if (name == "S234_nearestS1Timing.csv" || name == "S234_timingFailures.csv")
            CHECK(line.find("time_compatible_s1,currentlyCompatible,candidate_time_finite") !=
                  std::string::npos);
        std::size_t rows = 0;
        while (std::getline(input, line)) ++rows;
        CHECK(rows == (name == "S234_nearestS1Timing.csv" ? 8 :
                       name == "S234_timeWindowGain.csv" ? 2 * 7 :
                       name == "S234_timingFailures.csv" ? 7 : 24));
    }
    std::ifstream input(plotPath("S234_timingFailures.txt"));
    const std::string text{std::istreambuf_iterator<char>(input), {}};
    CHECK(text.find("Candidate columns: run,subrun,event,candidate_index") != std::string::npos);
    CHECK(text.find("Coincidence columns: run,subrun,event,index,sector,time_start,time_end,time") !=
          std::string::npos);
    CHECK(text.find("no_S1=1") != std::string::npos);
    CHECK(text.find("no_finite_S1=1") != std::string::npos);
    CHECK(text.find("Candidate 11,22,2,0,-1,0,150") != std::string::npos);
    CHECK(text.find("Coincidence 11,22,1,4,9,990,1001,999,123,7,8,9,12,4,0.25") !=
          std::string::npos);
    CHECK(fs::file_size(plotPath("S234_nearestS1Timing.pdf")) > 0);
    CHECK(fs::file_size(plotPath("S234_timeWindowGain.pdf")) > 0);
    slotDiagnostics.clear();
    writeS234TimeWindowDiagnostics();
    {
        TFile root(plotPath("S234_timeWindowGain.root").c_str());
        auto* tree = root.Get<TTree>("timeWindowGain");
        CHECK(tree && tree->GetEntries() == 2 * 7);
        Double_t fraction = 0;
        Long64_t denominator = -1;
        tree->SetBranchAddress("combinedORFraction", &fraction);
        tree->SetBranchAddress("denominator", &denominator);
        tree->GetEntry(0);
        CHECK(denominator == 0 && std::isnan(fraction));
        const auto* graph = root.Get<TGraph>("combined_OR_all_reference");
        CHECK(graph && graph->GetN() == 0);
    }
    fs::remove_all(directory);
}
}

int main()
{
    gROOT->SetBatch(kTRUE);
    initializeThresholds();
    testMath();
    testOutputs();
    if (failures) return 1;
    std::cout << "S234 time-window diagnostics tests passed\n";
    return 0;
}
