// Synthetic combination-counting and output regression tests.
// Build with the same ROOT/CLHEP flags as efficiencyMTMulti_timing_test.cc.
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"

#include <TError.h>
#include <TKey.h>
#include <TLeaf.h>
#include <set>
#include <unistd.h>

namespace {
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

using SidePE = std::array<float, 2 * N_LAYERS>;

mu2e::CrvHitInfoReco hit(int sector, float time, float x = 0, float y = 0,
                        const SidePE& pe = {})
{
    mu2e::CrvHitInfoReco result{};
    result.sectorType = sector;
    result.time = time;
    result.pos = XYZVectorF(x, y, 0);
    for (int i = 0; i < 2 * N_LAYERS; ++i) result.sidePEsPerLayer[i] = pe[i];
    return result;
}

SidePE layers(int side, std::initializer_list<int> indices, float value = 40)
{
    SidePE result{};
    for (int layer : indices) result[2 * layer + side] = value;
    return result;
}

Hits triplet(float distance = 0, float time = 0)
{
    return {hit(2, time, -300), hit(3, time + 1, 0, distance),
            hit(4, time + 2, 300)};
}

CandidateResponse response(const Hits& hits, float lo = 0, float hi = 2)
{
    return evaluateCandidate(Candidate{{0}, {1}, {}, lo, hi}, buildS1Cache(hits));
}

void sameCandidate(const Candidate& a, const Candidate& b)
{
    CHECK(a.s2Indices == b.s2Indices);
    CHECK(a.s3Indices == b.s3Indices);
    CHECK(a.s4Indices == b.s4Indices);
    CHECK(a.tMin == b.tMin && a.tMax == b.tMax);
}

void testEnumerationAndMerging()
{
    auto hits = triplet();
    CHECK(enumerateS23(hits).size() == 1);
    CHECK(enumerateS234(hits).size() == 1);
    sameCandidate(tupleCandidate(enumerateS23(hits).front()),
                  buildCandidatesS23(hits).front());
    sameCandidate(tupleCandidate(enumerateS234(hits).front()),
                  buildCandidatesS234(hits).front());
    hits.push_back(hit(2, 1, -299));
    CHECK(enumerateS23(hits).size() == 2);
    CHECK(enumerateS234(hits).size() == 2);
    CHECK(buildCandidatesS23(hits).size() == 1);
    CHECK(buildCandidatesS234(hits).size() == 1);
    CHECK(!isUnambiguousS234(buildCandidatesS234(hits).front()));

    // Connectivity is OR, not AND, and includes corresponding-sector time
    // proximity even without a shared index. Endpoints connect transitively.
    const std::vector<Coincidence<2>> chain{
        {{0, 1}, {0, 0}}, {{2, 3}, {25, 25}}, {{4, 5}, {50, 50}}};
    const auto merged = mergeCoincidences(chain, 25);
    CHECK(merged.size() == 1);
    CHECK(merged.front().s2Indices == std::vector<int>({0, 2, 4}));
    CHECK(merged.front().s3Indices == std::vector<int>({1, 3, 5}));
    CHECK(merged.front().tMin == 0 && merged.front().tMax == 50);
    CHECK(mergeCoincidences(std::vector<Coincidence<2>>{
        {{0, 1}, {0, 0}}, {{2, 3}, {26, 26}}}, 25).size() == 2);
    CHECK(mergeCoincidences(std::vector<Coincidence<2>>{
        {{0, 1}, {0, 0}}, {{0, 3}, {100, 100}}}, 25).size() == 1);
    CHECK(mergeCoincidences(std::vector<Coincidence<2>>{
        {{0, 1}, {0, 0}}, {{2, 3}, {25, 100}}}, 25).size() == 1);
    CHECK(mergeCoincidences(std::vector<Coincidence<3>>{
        {{0, 1, 2}, {0, 0, 0}}, {{3, 4, 5}, {25, 25, 25}},
        {{6, 7, 8}, {50, 50, 50}}}, 25).size() == 1);
    CHECK(mergeCoincidences(std::vector<Coincidence<3>>{}, 25).empty());

    hits = triplet();
    hits[1].time = 25;
    hits[2].time = 25;
    CHECK(enumerateS23(hits).size() == 1);
    CHECK(enumerateS234(hits).size() == 1);
    hits[2].time = std::nextafter(25.0f, 100.0f);
    CHECK(enumerateS234(hits).empty());
    for (int index = 0; index < 3; ++index) {
        for (float invalid : {std::numeric_limits<float>::quiet_NaN(),
                              std::numeric_limits<float>::infinity(),
                              -std::numeric_limits<float>::infinity()}) {
            hits = triplet();
            hits[index].time = invalid;
            CHECK(enumerateS234(hits).empty());
            CHECK(enumerateS23(hits).size() == (index == 2 ? 1u : 0u));
        }
    }
}

void testResponseCounts()
{
    ResponseCounts counts;
    accumulateResponse(counts, response(triplet()));
    CHECK(counts.totalCandidates == 1 && counts.passCombined[0] == 0);
    CHECK(counts.failCombined[0] == 1);

    Hits both{hit(1, 1, 0, 0, layers(0, {0, 1, 2})),
              hit(1, 1, 0, 0, layers(1, {1, 2, 3})),
              hit(1, 1, 0, 0, layers(0, {0, 1, 2}))};
    const auto r = response(both);
    CHECK(r.timeCompatibleS1 == 3);
    accumulateResponse(counts, r);
    CHECK(counts.totalCandidates == 2);
    CHECK(counts.passSide0[0] == 1 && counts.passSide1[0] == 1);
    CHECK(counts.passCombined[0] == 1); // OR and one pass per candidate.

    const auto pooled = response({hit(1, 1, 0, 0, layers(0, {0, 1})),
                                  hit(1, 1, 0, 0, layers(0, {2, 3}))});
    CHECK(pooled.side0 < MIN_PE_THRESHOLD);
    for (int layer = 0; layer < N_LAYERS; ++layer)
        CHECK(layerSidePasses(pooled, layer, 0, 40));
    accumulateResponse(counts, pooled);
    SidePE split{};
    split[0] = split[2] = split[5] = split[7] = 40;
    CHECK(response({hit(1, 1, 0, 0, split)}).side0 < MIN_PE_THRESHOLD);
    CHECK(response({hit(1, 1, 0, 0, split)}).side1 < MIN_PE_THRESHOLD);

    SidePE nan{};
    nan.fill(std::numeric_limits<float>::quiet_NaN());
    const auto nanResponse = response({hit(1, 1, 0, 0, nan)});
    CHECK(!atLeastOneLayerPasses(nanResponse, 0, 8));
    CHECK(!atLeastOneLayerPasses(nanResponse, 1, 8));
    accumulateResponse(counts, nanResponse);
    for (float invalid : {std::numeric_limits<float>::quiet_NaN(),
                          std::numeric_limits<float>::infinity()})
        CHECK(response({hit(1, invalid, 0, 0, layers(0, {0, 1, 2}))})
              .timeCompatibleS1 == 0);

    for (float time : {-48.0f, 50.0f})
        CHECK(response({hit(1, time, 0, 0, layers(0, {0, 1, 2}))}).side0 == 40);
    for (float time : {-48.01f, 50.01f})
        CHECK(response({hit(1, time, 0, 0, layers(0, {0, 1, 2}))})
              .timeCompatibleS1 == 0);
    for (int i = 0; i < N_KEYS; ++i) {
        CHECK(counts.passCombined[i] + counts.failCombined[i] == counts.totalCandidates);
        CHECK(counts.passSide0[i] + counts.failSide0[i] == counts.totalCandidates);
        CHECK(counts.passSide1[i] + counts.failSide1[i] == counts.totalCandidates);
        CHECK(counts.passCombined[i] >= counts.passSide0[i]);
        CHECK(counts.passCombined[i] <= counts.passSide0[i] + counts.passSide1[i]);
        for (int side = 0; side < 3; ++side) {
            const auto nominal = side == 0 ? counts.passCombined[i] :
                                 side == 1 ? counts.passSide0[i] : counts.passSide1[i];
            CHECK(nominal <= counts.passAtLeastOne[side][i]);
            if (i) CHECK(counts.passAtLeastOne[side][i] <= counts.passAtLeastOne[side][i - 1]);
            for (int layer = 0; layer < N_LAYERS; ++layer) {
                CHECK(counts.passLayer[layer][side][i] <= counts.passAtLeastOne[side][i]);
                if (i) CHECK(counts.passLayer[layer][side][i] <=
                             counts.passLayer[layer][side][i - 1]);
            }
        }
        if (i) CHECK(counts.passCombined[i] <= counts.passCombined[i - 1]);
    }
    const int equal = (40 - MIN_PE_THRESHOLD) / STEP_PE;
    CHECK(counts.passCombined[equal] == 1 && counts.passCombined[equal + 1] == 0);
}

std::array<AnalysisMode*, 6> modes()
{
    return {&modeS23, &modeS234, &modeS23All, &modeS234All,
            &modeS234AllNominal, &modeS234Merged};
}

struct Event {
    int run, subrun, number;
    Hits hits;
    std::array<long long, 6> totals;
    bool passing = false;
};

std::vector<Event> events()
{
    std::vector<Event> result;
    result.push_back({9, 9, 9, {}, {0, 0, 0, 0, 0, 0}});
    result.push_back({1, 2, 30, triplet(100), {1, 1, 1, 1, 1, 1}});
    auto shared = triplet();
    shared.push_back(hit(2, 1, -299));
    shared.push_back(hit(1, 1, 0, 0, layers(0, {0, 1, 2})));
    shared.push_back(hit(1, 1, 0, 0, layers(0, {0, 1, 2})));
    result.push_back({1, 1, 20, shared, {1, 0, 2, 2, 2, 1}, true});
    auto separate = triplet();
    const auto late = triplet(0, 100);
    separate.insert(separate.end(), late.begin(), late.end());
    result.push_back({2, 1, 10, separate, {2, 2, 2, 2, 2, 2}});
    auto invalid = triplet();
    invalid[1].pos = XYZVectorF(std::numeric_limits<float>::quiet_NaN(), 0, 0);
    result.push_back({1, 1, 10, invalid, {1, 0, 1, 1, 0, 1}});
    invalid = triplet();
    invalid[2].pos = invalid[0].pos;
    result.push_back({1, 1, 11, invalid, {1, 0, 1, 1, 0, 1}});
    result.push_back({1, 1, 12, triplet(std::nextafter(100.0f, 200.0f)),
                      {1, 0, 1, 1, 0, 1}});
    auto boundary = triplet(100);
    boundary.push_back(hit(1, 1, 0, 0, layers(0, {0, 1, 2})));
    result.push_back({1, 1, 13, boundary, {1, 1, 1, 1, 1, 1}, true});
    auto overflow = triplet();
    for (int i = 0; i < 20; ++i) overflow.push_back(hit(2, 0, -300 + i));
    result.push_back({1, 1, 14, overflow, {1, 0, 21, 21, 21, 1}});
    result.push_back({1, 1, 15, {hit(2, 0), hit(3, 0)}, {1, 0, 1, 0, 0, 0}});
    auto badTime = triplet();
    badTime[0].time = std::numeric_limits<float>::infinity();
    result.push_back({1, 1, 16, badTime, {0, 0, 0, 0, 0, 0}});
    return result;
}

void sameResponse(const ResponseCounts& a, const ResponseCounts& b)
{
    CHECK(a.totalCandidates == b.totalCandidates);
    CHECK(a.passCombined == b.passCombined && a.failCombined == b.failCombined);
    CHECK(a.passSide0 == b.passSide0 && a.failSide0 == b.failSide0);
    CHECK(a.passSide1 == b.passSide1 && a.failSide1 == b.failSide1);
    CHECK(a.passLayer == b.passLayer && a.passAtLeastOne == b.passAtLeastOne);
}

struct Snapshot {
    std::array<ResponseCounts, 6> responses;
    std::array<std::array<double, 22>, 6> histograms{};
};

Snapshot runEvents(unsigned slots, bool reverse, bool dataframe = false)
{
    auto input = events();
    if (reverse) std::reverse(input.begin(), input.end());
    std::unique_ptr<ROOT::RDataFrame> frame;
    if (dataframe) {
        if (slots > 1) ROOT::EnableImplicitMT(slots);
        else if (ROOT::IsImplicitMTEnabled()) ROOT::DisableImplicitMT();
        frame = std::make_unique<ROOT::RDataFrame>(input.size());
        std::cout << "Synthetic RDataFrame requested slots=" << slots
                  << ", actual slots=" << frame->GetNSlots() << '\n';
        CHECK(slots == 1 ? frame->GetNSlots() == 1 : frame->GetNSlots() > 1);
        slots = frame->GetNSlots();
    }
    for (auto* mode : modes()) {
        static_cast<ResponseCounts&>(*mode) = ResponseCounts{};
        mode->tracksPerEvent->Reset();
    }
    totalEvents = 0;
    slotDiagnostics.clear();
    slotDiagnostics.resize(slots);
    combinationSlots.clear();
    combinationSlots.resize(slots);
    std::array<long long, 6> expected{}, expectedPass{};
    std::array<std::array<long long, 21>, 4> multiplicities{};
    std::vector<std::array<DenominatorStages, 2>> expectedStages(slots);
    std::array<long long, 2> mismatch{}, rawMismatch{}, matchedMismatch{};
    for (std::size_t i = 0; i < input.size(); ++i) {
        const auto& e = input[i];
        if (!dataframe) efficiency(i % slots, e.number, e.run, e.subrun, e.hits);
        for (int m = 0; m < 6; ++m) {
            expected[m] += e.totals[m];
            if (e.passing) expectedPass[m] += e.totals[m];
        }
        for (int m = 0; m < 4; ++m)
            ++multiplicities[m][std::min(20LL, e.totals[m + 2])];
        const std::array<DenominatorStages, 2> stages{
            DenominatorStages{e.totals[2], e.totals[0], e.totals[0], e.totals[2]},
            DenominatorStages{e.totals[3], e.totals[5], e.totals[1], e.totals[4]}};
        for (int a = 0; a < 2; ++a) {
            expectedStages[i % slots][a].add(stages[a]);
            mismatch[a] += stages[a].differs();
            rawMismatch[a] += stages[a].raw != stages[a].merged;
            matchedMismatch[a] += stages[a].matched != stages[a].unique;
        }
    }
    if (frame) {
        frame->Define("event", [&](ULong64_t entry) { return input.at(entry).number; }, {"rdfentry_"})
            .Define("run", [&](ULong64_t entry) { return input.at(entry).run; }, {"rdfentry_"})
            .Define("subrun", [&](ULong64_t entry) { return input.at(entry).subrun; }, {"rdfentry_"})
            .Define("crvcoincs", [&](ULong64_t entry) { return input.at(entry).hits; }, {"rdfentry_"})
            .ForeachSlot(efficiency, {"event", "run", "subrun", "crvcoincs"});
        frame.reset();
        if (ROOT::IsImplicitMTEnabled()) ROOT::DisableImplicitMT();
    }
    CHECK(totalEvents == input.size());
    std::array<long long, 2> foundMismatch{}, foundRawMismatch{}, foundMatchedMismatch{};
    std::array<long long, 2> foundEvents{};
    for (unsigned s = 0; s < slots; ++s) {
        for (int a = 0; a < 2; ++a) {
            const auto& got = combinationSlots[s].totals[a];
            const auto& want = expectedStages[s][a];
            if (!dataframe) {
                CHECK(got.raw == want.raw && got.merged == want.merged &&
                      got.unique == want.unique && got.matched == want.matched);
                CHECK(combinationSlots[s].events[a] ==
                      static_cast<long long>((input.size() + slots - 1 - s) / slots));
            }
            foundEvents[a] += combinationSlots[s].events[a];
            foundMismatch[a] += combinationSlots[s].mismatches[a];
            foundRawMismatch[a] += combinationSlots[s].rawMergedMismatches[a];
            foundMatchedMismatch[a] += combinationSlots[s].matchedUniqueMismatches[a];
        }
    }
    CHECK(foundMismatch == mismatch);
    CHECK(foundRawMismatch == rawMismatch);
    CHECK(foundMatchedMismatch == matchedMismatch);
    for (auto count : foundEvents) CHECK(count == static_cast<long long>(input.size()));
    // No debug files/trees exist: denominator bookkeeping must not need them.
    // Accumulate the legacy records without invoking unrelated fit diagnostics.
    for (const auto& slot : slotDiagnostics) {
        for (const auto& r : slot.s23) accumulateResponse(modeS23, r.response);
        for (const auto& r : slot.s234)
            if (r.candidateIndex >= 0) accumulateResponse(modeS234, r.response);
    }
    aggregateCombinations();
    Snapshot result;
    for (int m = 0; m < 6; ++m) {
        const auto& mode = *modes()[m];
        CHECK(!mode.debugTree && !mode.debugFile && !mode.debugText.is_open());
        CHECK(mode.totalCandidates == expected[m]);
        CHECK(mode.passCombined.front() == expectedPass[m]);
        CHECK(mode.passSide0.front() == expectedPass[m]);
        CHECK(mode.passSide1.front() == 0);
        validateLayerResponse(mode);
        CHECK(mode.tracksPerEvent->GetEntries() == input.size());
        result.responses[m] = mode;
        for (int b = 0; b < 22; ++b)
            result.histograms[m][b] = mode.tracksPerEvent->GetBinContent(b);
        if (m >= 2) {
            for (int b = 0; b <= 20; ++b)
                CHECK(mode.tracksPerEvent->GetBinContent(b + 1) == multiplicities[m - 2][b]);
        }
    }
    CHECK(modeS23All.tracksPerEvent->GetBinContent(21) == 1);
    CHECK(modeS234All.tracksPerEvent->GetBinContent(21) == 1);
    CHECK(modeS234AllNominal.tracksPerEvent->GetBinContent(21) == 1);
    CHECK(modeS234AllNominal.totalCandidates <= modeS234All.totalCandidates);
    CHECK(modeS234.totalCandidates <= modeS234Merged.totalCandidates);
    return result;
}

std::vector<std::string> columns(const std::string& row)
{
    std::istringstream stream(row);
    std::vector<std::string> result;
    std::string field;
    while (std::getline(stream, field, ',')) result.push_back(field);
    return result;
}

void fileExists(const std::string& name)
{
    CHECK(std::filesystem::exists(plotPath(name)));
    if (std::filesystem::exists(plotPath(name)))
        CHECK(std::filesystem::file_size(plotPath(name)) > 0);
}

void testCount8CSV()
{
    const std::string selection = "Q_bin [10,20] \"quoted\"";
    const std::string stem = plotPath("quoted_count8");
    persistCount8(stem, {{selection, "combined_OR", 2, 3, true}});
    std::ifstream csv(stem + "_8PECounts.csv");
    std::string row;
    CHECK(bool(std::getline(csv, row)));
    CHECK(row == "selection,side,pe_threshold,passes,total,available,defined");
    CHECK(bool(std::getline(csv, row)));
    CHECK(row == "\"Q_bin [10,20] \"\"quoted\"\"\",\"combined_OR\",8,2,3,1,1");
    CHECK(!std::getline(csv, row));
    TFile root((stem + "_8PECounts.root").c_str());
    CHECK(!root.IsZombie());
    auto* tree = root.Get<TTree>("counts8PE");
    CHECK(tree && tree->GetEntries() == 1);
    if (!tree) return;
    std::string* savedSelection = nullptr;
    std::string* savedSide = nullptr;
    Long64_t passes = 0, total = 0;
    Int_t threshold = 0;
    Bool_t available = false, defined = false;
    tree->SetBranchAddress("selection", &savedSelection);
    tree->SetBranchAddress("side", &savedSide);
    tree->SetBranchAddress("peThreshold", &threshold);
    tree->SetBranchAddress("passes", &passes);
    tree->SetBranchAddress("total", &total);
    tree->SetBranchAddress("available", &available);
    tree->SetBranchAddress("defined", &defined);
    tree->GetEntry(0);
    CHECK(savedSelection && *savedSelection == selection);
    CHECK(savedSide && *savedSide == "combined_OR");
    CHECK(threshold == 8 && passes == 2 && total == 3 && available && defined);
    tree->ResetBranchAddresses();
    delete savedSelection;
    delete savedSide;
}

void testDenominatorOutputs()
{
    std::ostringstream printed;
    auto* previous = std::cout.rdbuf(printed.rdbuf());
    try {
        writeDenominatorComparison();
    } catch (...) {
        std::cout.rdbuf(previous);
        throw;
    }
    std::cout.rdbuf(previous);
    CHECK(combinationSlots.empty());
    for (const char* suffix : {".csv", "_totals.csv", ".root", ".txt"})
        fileExists("combinationComparison" + std::string(suffix));
    std::ifstream csv(plotPath("combinationComparison.csv"));
    std::string row;
    std::getline(csv, row);
    CHECK(row == "run,subrun,event,analysis,policy,raw_all,merged_components,final_unique,"
                 "matched_all,raw_minus_merged,merged_minus_unique,matched_minus_unique");
    std::tuple<int, int, int, std::string> last{};
    std::array<std::array<long long, 3>, 2> deltas{};
    int rows = 0;
    std::size_t previousPrint = 0;
    while (std::getline(csv, row)) {
        const auto c = columns(row);
        CHECK(c.size() == 12);
        if (c.size() != 12) continue;
        const auto id = std::make_tuple(std::stoi(c[0]), std::stoi(c[1]),
                                       std::stoi(c[2]), c[3]);
        CHECK(last < id);
        last = id;
        const long long raw = std::stoll(c[5]), merged = std::stoll(c[6]);
        const long long unique = std::stoll(c[7]), matched = std::stoll(c[8]);
        CHECK(std::stoll(c[9]) == raw - merged);
        CHECK(std::stoll(c[10]) == merged - unique);
        CHECK(std::stoll(c[11]) == matched - unique);
        const int a = c[3] == "S23" ? 0 : 1;
        for (int d = 0; d < 3; ++d) deltas[a][d] += std::stoll(c[9 + d]);
        const std::string marker = "Denominator mismatch RUN " + c[0] + ", SUBRUN " +
            c[1] + ", EVENT " + c[2] + " [" + c[3] + "]";
        const auto position = printed.str().find(marker);
        CHECK(position != std::string::npos);
        if (rows) CHECK(position > previousPrint);
        previousPrint = position;
        // Invalid/no-S1 events must still be reported.
        if (c[2] == "10") CHECK(raw == 1 && unique == 0 && matched == 0);
        ++rows;
    }
    CHECK(rows == 7);
    std::ifstream totals(plotPath("combinationComparison_totals.csv"));
    std::getline(totals, row);
    for (int a = 0; a < 2; ++a) {
        CHECK(bool(std::getline(totals, row)));
        const auto c = columns(row);
        CHECK(c.size() == 13);
        if (c.size() != 13) continue;
        CHECK(std::stoll(c[0]) == static_cast<long long>(events().size()));
        for (int d = 0; d < 3; ++d) CHECK(std::stoll(c[10 + d]) == deltas[a][d]);
    }
    TFile root(plotPath("combinationComparison.root").c_str());
    CHECK(!root.IsZombie());
    auto* tree = root.Get<TTree>("denominatorComparison");
    auto* sums = root.Get<TTree>("denominatorTotals");
    CHECK(tree && tree->GetEntries() == rows);
    CHECK(sums && sums->GetEntries() == 2);
    if (tree) {
        for (const char* name : {"run", "subrun", "event", "analysis", "policy",
             "allCombinations", "mergedComponents", "finalUnique", "matchedAllCombinations",
             "rawMinusMerged", "mergedMinusUnique", "matchedMinusUnique"})
            CHECK(tree->GetBranch(name));
        CHECK(std::string(tree->GetLeaf("rawMinusMerged")->GetTypeName()) == "Long64_t");
    }
    CHECK(printed.str().find("EVENT 30 [") == std::string::npos);
    CHECK(printed.str().find("EVENT 9 [") == std::string::npos);
}

void testResponseOutputs(const AnalysisMode& mode)
{
    fileExists(mode.prefix + "_thresholdEff.pdf");
    fileExists(mode.prefix + "_thresholdFailedEvents.pdf");
    fileExists("uniqueTracksPerEvent_" + mode.prefix + ".pdf");
    const std::string stem = mode.prefix + "_inefficiencyVsPE";
    for (const char* suffix : {".csv", ".txt", ".root", "_atLeast3of4_logy.pdf",
         "_singleLayer_logy.pdf", "_atLeast1of4_singleLayer_vs_atLeast3of4_logy.pdf"})
        fileExists(stem + suffix);
    TFile root(plotPath(stem + ".root").c_str());
    CHECK(!root.IsZombie());
    auto* tree = root.Get<TTree>("inefficiency");
    CHECK(tree && tree->GetEntries() == 18 * N_KEYS);
    if (!tree) return;
    for (const char* name : {"mode", "analysis", "policy", "selectionType", "requiredLayers", "layerIndex",
         "sideIndex", "side", "peThreshold", "total", "passes", "failures", "efficiency",
         "efficiencyLower", "efficiencyUpper", "inefficiency", "inefficiencyLower",
         "inefficiencyUpper", "confidenceLevel"})
        CHECK(tree->GetBranch(name));
    Long64_t total = 0, passes = 0, failed = 0;
    Int_t threshold = 0, side = 0, layer = 0;
    std::string* type = nullptr;
    std::string* name = nullptr;
    std::string* analysis = nullptr;
    std::string* policy = nullptr;
    Double_t efficiencyValue = 0, efficiencyLow = 0, efficiencyHigh = 0;
    tree->SetBranchAddress("mode", &name);
    tree->SetBranchAddress("analysis", &analysis);
    tree->SetBranchAddress("policy", &policy);
    tree->SetBranchAddress("selectionType", &type);
    tree->SetBranchAddress("sideIndex", &side);
    tree->SetBranchAddress("layerIndex", &layer);
    tree->SetBranchAddress("peThreshold", &threshold);
    tree->SetBranchAddress("total", &total);
    tree->SetBranchAddress("passes", &passes);
    tree->SetBranchAddress("failures", &failed);
    tree->SetBranchAddress("efficiency", &efficiencyValue);
    tree->SetBranchAddress("efficiencyLower", &efficiencyLow);
    tree->SetBranchAddress("efficiencyUpper", &efficiencyHigh);
    std::set<std::tuple<std::string, int, int, int>> keys;
    for (Long64_t row = 0; row < tree->GetEntries(); ++row) {
        tree->GetEntry(row);
        CHECK(name && *name == mode.prefix);
        CHECK(analysis && *analysis == mode.prefix.substr(0, mode.prefix.find('_')));
        CHECK(policy && *policy == mode.description);
        CHECK(total == mode.totalCandidates && passes + failed == total);
        CHECK(passes >= 0 && passes <= total);
        CHECK(std::fabs(efficiencyValue - static_cast<double>(passes) / total) < 1e-12);
        CHECK(0 <= efficiencyLow && efficiencyLow <= efficiencyValue);
        CHECK(efficiencyValue <= efficiencyHigh && efficiencyHigh <= 1);
        const int i = (threshold - MIN_PE_THRESHOLD) / STEP_PE;
        if (type && *type == "single_layer")
            CHECK(passes == mode.passLayer.at(layer).at(side).at(i));
        else if (type && *type == "at_least_1_of_4")
            CHECK(passes == mode.passAtLeastOne.at(side).at(i));
        else
            CHECK(passes == (side == 0 ? mode.passCombined : side == 1 ?
                             mode.passSide0 : mode.passSide1).at(i));
        if (type) CHECK(keys.emplace(*type, layer, side, threshold).second);
    }
    tree->ResetBranchAddresses();
    delete name;
    delete type;
    delete analysis;
    delete policy;
    std::set<std::string> objects;
    TIter next(root.GetListOfKeys());
    while (auto* key = static_cast<TKey*>(next())) CHECK(objects.insert(key->GetName()).second);
}

void testOverlay(const AnalysisMode& unique, const AnalysisMode& all, const std::string& tag)
{
    writeCombinationOverlay(unique, all, tag, "synthetic matching policy");
    const auto stem = tag + "_combinationComparison";
    for (const char* suffix : {".root", ".csv", ".pdf"}) fileExists(stem + suffix);
    TFile root(plotPath(stem + ".root").c_str());
    auto* tree = root.Get<TTree>("comparisonResponse");
    CHECK(tree && tree->GetEntries() == 6 * N_KEYS);
    if (tree) {
        for (const char* name : {"mode", "policy", "side", "peThreshold", "total", "passes",
             "failures", "efficiency", "efficiencyLower", "efficiencyUpper"})
            CHECK(tree->GetBranch(name));
        Long64_t total = 0, pass = 0, fail = 0;
        Int_t threshold = 0;
        std::string* mode = nullptr;
        std::string* side = nullptr;
        tree->SetBranchAddress("mode", &mode);
        tree->SetBranchAddress("side", &side);
        tree->SetBranchAddress("peThreshold", &threshold);
        tree->SetBranchAddress("total", &total);
        tree->SetBranchAddress("passes", &pass);
        tree->SetBranchAddress("failures", &fail);
        for (Long64_t row = 0; row < tree->GetEntries(); ++row) {
            tree->GetEntry(row);
            const auto& expected = mode && *mode == all.prefix ? all : unique;
            CHECK(mode && (*mode == all.prefix || *mode == unique.prefix));
            CHECK(total == expected.totalCandidates && pass + fail == total);
            const int i = (threshold - MIN_PE_THRESHOLD) / STEP_PE;
            CHECK(pass == (side && *side == "combined_OR" ? expected.passCombined :
                           side && *side == "side0" ? expected.passSide0 : expected.passSide1).at(i));
        }
        tree->ResetBranchAddresses();
        delete mode;
        delete side;
    }
    for (const auto* mode : {&unique, &all}) {
        for (const char* side : RESPONSE_SIDE_NAMES) {
            auto* graph = root.Get<TGraphAsymmErrors>((mode->prefix + "_" + side).c_str());
            CHECK(graph && graph->GetN() == N_KEYS);
        }
    }
}

void rootMessages(int level, Bool_t abort, const char* location, const char* message)
{
    if (level >= kWarning) ++failures;
    DefaultErrorHandler(level, abort, location, message);
}

void testAnnotationEdges()
{
    CHECK(count8Label("empty", 0, 0).find("(NA)") != std::string::npos);
    CHECK(count8Label("missing", 0, 3, false).find("NA/3") != std::string::npos);
    const int firstThreshold = keyList.front();
    keyList.front() = 9;
    CHECK(annotation8Index() == -1);
    CHECK(count8Label("missing", modeS23All.passCombined,
                      modeS23All.totalCandidates).find("NA/") != std::string::npos);
    writeCombinationOverlay(modeS23, modeS23All, "missing8", "No 8 PE threshold");
    fileExists("missing8_combinationComparison.pdf");
    keyList.front() = firstThreshold;

    AnalysisMode empty("synthetic_emptyD", "No synthetic candidates", true);
    initializeMode(empty);
    std::unique_ptr<TH1D> tracks(empty.tracksPerEvent);
    empty.tracksPerEvent->Fill(0);
    finishMode(empty);
    writeCombinationOverlay(empty, modeS23All, "emptyD", "Empty unique denominator");
    fileExists("synthetic_emptyD_inefficiencyVsPE_atLeast3of4_logy.pdf");
    fileExists("emptyD_combinationComparison.pdf");
    TFile root(plotPath("emptyD_combinationComparison.root").c_str());
    auto* graph = root.Get<TGraphAsymmErrors>("synthetic_emptyD_combined_OR");
    CHECK(graph && graph->GetN() == 0);
    auto* tree = root.Get<TTree>("comparisonResponse");
    CHECK(tree && tree->GetEntries() == 6 * N_KEYS);
    if (tree) {
        Long64_t total = -1;
        Double_t efficiencyValue = 0;
        tree->SetBranchAddress("total", &total);
        tree->SetBranchAddress("efficiency", &efficiencyValue);
        tree->GetEntry(0);
        CHECK(total == 0 && std::isnan(efficiencyValue));
        tree->ResetBranchAddresses();
    }
    empty.tracksPerEvent = nullptr;
}

void testModernDiagnosticPlots()
{
    static_cast<ResponseCounts&>(modeS23) = ResponseCounts{};
    static_cast<ResponseCounts&>(modeS234) = ResponseCounts{};
    s234Stability = S234Stability{};
    for (auto& slot : slotDiagnostics) {
        for (auto& record : slot.s23) record.failure.reset();
        for (auto& record : slot.s234) record.failure.reset();
    }
    aggregateDiagnostics();
    CHECK(s234Stability.reference.retained > 0);
    CHECK(modeS234.totalCandidates > 0);
    writeS234Stability();
    writeS234TrackQuality();
    writeS234LineFitQuality();
    writeS234VetoEfficiencyVsQ();
    writeS234TimeConsistency();
    const std::array<std::pair<const char*, const char*>, 6> outputs{{
        {"S234_distanceStability", "distanceStability"},
        {"S234_trackQualityEfficiency", "trackQualityCounts"},
        {"S234_lineFitQuality", "lineFitQuality"},
        {"S234_vetoEfficiencyVsQ", "vetoEfficiencyCounts"},
        {"S234_timeConsistency", "timeConsistency"},
        {"S234_timingComparison", "timingCandidates"}}};
    for (const auto& [stem, name] : outputs) {
        for (const char* suffix : {".pdf", ".csv", ".root"})
            fileExists(std::string(stem) + suffix);
        TFile root(plotPath(std::string(stem) + ".root").c_str());
        auto* tree = root.Get<TTree>(name);
        CHECK(tree && tree->GetEntries() > 0);
    }
    for (const char* stem : {"S234_distanceStability", "S234_lineFitQuality",
                            "S234_vetoEfficiencyVsQ", "S234_timeConsistency"}) {
        fileExists(std::string(stem) + "_8PECounts.csv");
        fileExists(std::string(stem) + "_8PECounts.root");
        TFile root(plotPath(std::string(stem) + "_8PECounts.root").c_str());
        auto* tree = root.Get<TTree>("counts8PE");
        CHECK(tree && tree->GetEntries() > 0);
        if (tree) {
            for (const char* name : {"selection", "side", "peThreshold",
                                    "passes", "total", "available", "defined"})
                CHECK(tree->GetBranch(name));
        }
    }
    fileExists("S234_spaceVsFixedSpeedTiming.pdf");
    fileExists("S234_spaceVsTimeConsistency.pdf");
    makeS1Plots();
    for (const char* name : {"sector1PEs.pdf", "sector1SidePEsPerLayer.pdf",
                             "s1SidePEsCoinc.pdf"})
        fileExists(name);
}
}

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    const auto oldHandler = SetErrorHandler(rootMessages);
    const auto output = std::filesystem::temp_directory_path() /
        ("efficiency_combinations_test_" + std::to_string(getpid()));
    std::filesystem::create_directories(output);
    selectionOptions.outputDir = output.string();
    initializeThresholds();
    testCount8CSV();
    testEnumerationAndMerging();
    testResponseCounts();
    initializeS1Histograms();
    std::vector<std::unique_ptr<TH1D>> owned;
    for (auto* h : {hS1PEs, hS1SidePEs, hS1SidePEsZoom}) owned.emplace_back(h);
    for (int l = 0; l < N_LAYERS; ++l)
        for (int s = 0; s < 2; ++s) {
            owned.emplace_back(hEachS1SidePEs[l][s]);
            owned.emplace_back(hEachS1SidePEsZoom[l][s]);
        }
    for (auto* mode : modes()) {
        if (mode->aggregateOnly) initializeMode(*mode);
        else mode->tracksPerEvent = new TH1D(("testTracks" + mode->prefix).c_str(),
                                             "", 20, -0.5, 19.5);
        CHECK(mode->tracksPerEvent->GetDirectory() == nullptr);
        owned.emplace_back(mode->tracksPerEvent);
    }
    const int canvases = gROOT->GetListOfCanvases()->GetSize();
    const auto first = runEvents(1, false);
    const auto second = runEvents(3, true);
    const auto dataframeSingle = runEvents(1, false, true);
    const auto dataframeMulti = runEvents(3, true, true);
    for (int m = 0; m < 6; ++m) {
        sameResponse(first.responses[m], second.responses[m]);
        CHECK(first.histograms[m] == second.histograms[m]);
        sameResponse(first.responses[m], dataframeSingle.responses[m]);
        sameResponse(first.responses[m], dataframeMulti.responses[m]);
        CHECK(first.histograms[m] == dataframeSingle.histograms[m]);
        CHECK(first.histograms[m] == dataframeMulti.histograms[m]);
    }
    testDenominatorOutputs();
    for (auto* mode : combinationModes()) {
        finishMode(*mode);
        CHECK(!std::filesystem::exists(plotPath("ineffEvents_" + mode->prefix + ".root")));
        testResponseOutputs(*mode);
    }
    testOverlay(modeS23, modeS23All, "S23_timeOnly");
    testOverlay(modeS234Merged, modeS234All, "S234_timeOnly");
    testOverlay(modeS234, modeS234AllNominal, "S234_nominal");
    testAnnotationEdges();
    testModernDiagnosticPlots();
    CHECK(gROOT->GetListOfCanvases()->GetSize() == canvases);
    for (auto* mode : modes()) mode->tracksPerEvent = nullptr;
    slotDiagnostics.clear();
    s234Stability = S234Stability{};
    owned.clear();
    std::filesystem::remove_all(output);
    SetErrorHandler(oldHandler);
    std::cout << "Combination tests: " << failures << " failures\n";
    return failures ? 1 : 0;
}
