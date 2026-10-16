// Synthetic tests without input data. Also run with WRITE_DEBUG_FAILS=false.
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"

#include <unistd.h>

namespace {
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

mu2e::CrvHitInfoReco hit(int sector, float time, float x = 0, float y = 0)
{
    mu2e::CrvHitInfoReco result{};
    result.sectorType = sector;
    result.time = time;
    result.pos = XYZVectorF(x, y, 0);
    return result;
}

Hits triplet(float distance = 0)
{
    return {hit(2, 0, -300), hit(3, 1, 0, distance), hit(4, 2, 300)};
}

mu2e::CrvHitInfoReco s1(bool bothSides = false)
{
    auto result = hit(1, 1);
    for (int layer = 0; layer < MIN_LAYERS; ++layer) {
        result.sidePEsPerLayer[2 * layer] = MIN_PE_THRESHOLD;
        if (bothSides) result.sidePEsPerLayer[2 * layer + 1] = MIN_PE_THRESHOLD;
    }
    return result;
}

std::array<AnalysisMode*, 10> modes()
{
    return {&modeS23, &modeS23All, &modeS234, &modeS234All,
            &modeS234AllNominal, &modeS234Merged, &modeS234NoTrkQual,
            &modeS234AllNoTrkQual, &modeS234TrkQual, &modeS234AllTrkQual};
}

const FailedResponseEvent* rowFor(int event, FailedResponseCase analysis)
{
    for (const auto& slot : combinationSlots)
        for (const auto& row : slot.failedEvents)
            if (row.event == event && row.analysis == analysis) return &row;
    return nullptr;
}

void checkRow(int event, FailedResponseCase analysis, long long denominator,
              long long side0, long long side1, long long combined)
{
    const auto* row = rowFor(event, analysis);
    CHECK(row);
    if (!row) return;
    CHECK(row->counts.denominator == denominator);
    CHECK(row->counts.side0 == side0);
    CHECK(row->counts.side1 == side1);
    CHECK(row->counts.combined == combined);
}

std::string run(unsigned slots, bool reverse, bool configured)
{
    selectionOptions = SelectionOptions{};
    selectionOptions.outputDir = "reports";
    if (configured) {
        selectionOptions.distanceMM = 300;
        selectionOptions.freeRMS = 1.5;
    }
    totalEvents = 0;
    slotDiagnostics.clear();
    slotDiagnostics.resize(slots);
    combinationSlots.clear();
    combinationSlots.resize(slots);
    for (auto* mode : modes()) {
        static_cast<ResponseCounts&>(*mode) = ResponseCounts{};
        if (mode->tracksPerEvent) mode->tracksPerEvent->Reset();
    }
    struct Event { int run, subrun, number; Hits hits; };
    auto side0 = triplet();
    side0.push_back(s1());
    auto multiple = triplet();
    multiple.push_back(hit(2, 1, -299));
    auto badTiming = triplet();
    badTiming[1].time = 20;
    auto both = triplet();
    both.push_back(s1(true));
    auto mixed = both;
    auto late = triplet();
    for (auto& coincidence : late) coincidence.time += 100;
    mixed.insert(mixed.end(), late.begin(), late.end());
    std::vector<Event> events{
        {9, 9, 0, {}}, {3, 2, 1, triplet()}, {1, 4, 2, side0},
        {1, 2, 3, multiple}, {1, 2, 4, triplet(250)},
        {2, 1, 5, badTiming}, {1, 2, 6, both}, {1, 2, 7, triplet(400)},
        {3, 1, 8, mixed}};
    if (reverse) std::reverse(events.begin(), events.end());
    for (std::size_t i = 0; i < events.size(); ++i) {
        const auto& e = events[i];
        efficiency(i % slots, e.number, e.run, e.subrun, e.hits);
    }
    for (auto analysis : {FailedResponseCase::s23, FailedResponseCase::s23All,
                          FailedResponseCase::s234, FailedResponseCase::s234All,
                          FailedResponseCase::s234AllNominal, FailedResponseCase::s234Merged,
                          FailedResponseCase::s234TrkQual, FailedResponseCase::s234AllTrkQual}) {
        CHECK(!rowFor(0, analysis)); // No denominator is not a failure.
        CHECK(!rowFor(6, analysis)); // Both sides pass exactly at threshold.
        checkRow(1, analysis, 1, 1, 1, 1); // No S1 stays in every denominator.
        checkRow(2, analysis, 1, 0, 1, 0); // Side failure is not a combined failure.
        checkRow(8, analysis, 2, 1, 1, 1); // One pass plus one failure still lists the event.
    }
    checkRow(3, FailedResponseCase::s23, 1, 1, 1, 1);
    checkRow(3, FailedResponseCase::s23All, 2, 2, 2, 2);
    checkRow(3, FailedResponseCase::s234All, 2, 2, 2, 2);
    checkRow(3, FailedResponseCase::s234AllNominal, 2, 2, 2, 2);
    checkRow(3, FailedResponseCase::s234Merged, 1, 1, 1, 1);
    CHECK(!rowFor(3, FailedResponseCase::s234)); // Ambiguous merged component.
    CHECK(!rowFor(3, FailedResponseCase::s234TrkQual));
    CHECK(!rowFor(4, FailedResponseCase::s234));
    CHECK(!rowFor(4, FailedResponseCase::s234AllNominal));
    checkRow(4, FailedResponseCase::s234Merged, 1, 1, 1, 1);
    if (configured) {
        checkRow(4, FailedResponseCase::s234TrkQual, 1, 1, 1, 1);
        checkRow(4, FailedResponseCase::s234AllTrkQual, 1, 1, 1, 1);
        CHECK(!rowFor(5, FailedResponseCase::s234TrkQual));
        CHECK(!rowFor(5, FailedResponseCase::s234AllTrkQual));
    } else {
        CHECK(!rowFor(4, FailedResponseCase::s234TrkQual));
        CHECK(!rowFor(4, FailedResponseCase::s234AllTrkQual));
        checkRow(5, FailedResponseCase::s234TrkQual, 1, 1, 1, 1);
    }
    CHECK(!rowFor(7, FailedResponseCase::s234TrkQual));
    CHECK(!rowFor(7, FailedResponseCase::s234AllTrkQual));

    // Reconcile each baseline failure count with the unchanged response counters.
    aggregateTrackQualityModes();
    for (const auto& slot : slotDiagnostics) {
        for (const auto& record : slot.s23) accumulateResponse(modeS23, record.response);
        for (const auto& record : slot.s234)
            if (record.candidateIndex >= 0) accumulateResponse(modeS234, record.response);
    }
    aggregateCombinations();
    copyNoTrackQualityBaselines();
    const std::array<FailedResponseCase, 10> analyses{
        FailedResponseCase::s23, FailedResponseCase::s23All, FailedResponseCase::s234,
        FailedResponseCase::s234All, FailedResponseCase::s234AllNominal,
        FailedResponseCase::s234Merged, FailedResponseCase::s234Merged,
        FailedResponseCase::s234All, FailedResponseCase::s234TrkQual,
        FailedResponseCase::s234AllTrkQual};
    const auto assessed = modes();
    for (std::size_t i = 0; i < assessed.size(); ++i) {
        FailedCandidateCounts sum;
        for (const auto& slot : combinationSlots)
            for (const auto& row : slot.failedEvents) {
                if (row.analysis != analyses[i]) continue;
                CHECK(row.counts.denominator > 0);
                sum.denominator += row.counts.denominator;
                sum.side0 += row.counts.side0;
                sum.side1 += row.counts.side1;
                sum.combined += row.counts.combined;
            }
        CHECK(sum.side0 == assessed[i]->failSide0[0]);
        CHECK(sum.side1 == assessed[i]->failSide1[0]);
        CHECK(sum.combined == assessed[i]->failCombined[0]);
        CHECK(sum.denominator + 1 == assessed[i]->totalCandidates); // Both-sides-pass event.
        CHECK(!assessed[i]->debugFile && !assessed[i]->debugTree);
    }

    writeFailedEvents(); // Always on, even when WRITE_DEBUG_FAILS is false.
    const auto path = plotPath("failedEvents.txt");
    CHECK(std::filesystem::exists(path));
    std::ifstream input(path);
    const std::string text{std::istreambuf_iterator<char>(input),
                           std::istreambuf_iterator<char>()};
    CHECK(text.find("event contains at least one failed candidate") != std::string::npos);
    CHECK(text.find("not a whole-event veto") != std::string::npos);
    CHECK(text.find("individual layers, atLeastOne, or other PE thresholds") != std::string::npos);
    CHECK(text.find("S1234 has no S1 pass/fail") != std::string::npos);
    for (const auto* mode : assessed)
        CHECK(text.find("[" + mode->prefix + "]") != std::string::npos);
    std::istringstream lines(text);
    std::string line;
    std::tuple<int, int, int> previous{};
    bool first = true;
    int sections = 0;
    while (std::getline(lines, line)) {
        if (!line.empty() && line.front() == '[') {
            ++sections;
            first = true;
        }
        std::istringstream values(line);
        int run, subrun, event;
        long long denominator, side0, side1, combined;
        if (!(values >> run >> subrun >> event >> denominator >> side0 >> side1 >> combined))
            continue;
        const auto id = std::make_tuple(run, subrun, event);
        CHECK(first || previous < id);
        previous = id;
        first = false;
        CHECK(denominator > 0);
        CHECK(side0 || side1 || combined);
        CHECK(combined <= side0 && combined <= side1);
        CHECK(side0 <= denominator && side1 <= denominator);
    }
    CHECK(sections == 10);
    return text;
}

void testLayerSemantics()
{
    auto insufficient = s1();
    insufficient.sidePEsPerLayer[2 * (MIN_LAYERS - 1)] = 0;
    auto complementary = hit(1, 1);
    complementary.sidePEsPerLayer[2 * (MIN_LAYERS - 1)] = MIN_PE_THRESHOLD;
    const Candidate candidate{{0}, {1}, {}, 0, 2};
    FailedCandidateCounts counts;
    // Layers from different S1 coincidences must not be pooled to pass.
    counts.add(evaluateCandidate(candidate, buildS1Cache({insufficient, complementary})));
    CHECK(counts.denominator == 1);
    CHECK(counts.side0 == 1 && counts.side1 == 1 && counts.combined == 1);
}
}

int main()
{
    gROOT->SetBatch(kTRUE);
    TH1::AddDirectory(kFALSE);
    initializeThresholds();
    const auto original = std::filesystem::current_path();
    const auto output = std::filesystem::temp_directory_path() /
        ("failedEvents_test_output_" + std::to_string(getpid()));
    std::filesystem::create_directories(output / "reports");
    std::filesystem::current_path(output);
    initializeS1Histograms();
    std::vector<std::unique_ptr<TH1D>> trackHistograms;
    for (auto* mode : modes()) {
        trackHistograms.push_back(std::make_unique<TH1D>(
            ("testTracks_" + mode->prefix).c_str(), "", 20, -.5, 19.5));
        mode->tracksPerEvent = trackHistograms.back().get();
    }
    testLayerSemantics();
    const auto single = run(1, false, false);
    CHECK(run(3, true, false) == single);
    const auto configured = run(1, false, true);
    CHECK(run(3, true, true) == configured);
    CHECK(configured != single);
    // Even a wholly empty dataset produces a report with explicit empty cases.
    combinationSlots.clear();
    writeFailedEvents();
    std::ifstream empty(plotPath("failedEvents.txt"));
    const std::string emptyText{std::istreambuf_iterator<char>(empty),
                                std::istreambuf_iterator<char>()};
    CHECK(emptyText.find("(none)") != std::string::npos);
    std::filesystem::current_path(original);
    std::filesystem::remove_all(output);
    std::cout << "Failed-event report tests: " << failures << " failures\n";
    return failures ? 1 : 0;
}
