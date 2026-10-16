// Synthetic tests without input data; see the README for the build command.
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"

#include <TLeaf.h>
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

void testAssociation()
{
    auto hits = triplet();
    auto tuples = enumerateS234(hits);
    CHECK(enumerateS1234(tuples, hits).empty());
    for (float time : {std::numeric_limits<float>::quiet_NaN(),
                       std::numeric_limits<float>::infinity(),
                       -std::numeric_limits<float>::infinity()})
        hits.push_back(hit(1, time));
    CHECK(enumerateS1234(tuples, hits).empty());
    hits.push_back(hit(1, -48));
    hits.push_back(hit(1, 50));
    hits.push_back(hit(1, std::nextafter(-48.0f, -100.0f)));
    hits.push_back(hit(1, std::nextafter(50.0f, 100.0f)));
    // A match with only one endpoint must not suffice.
    hits.push_back(hit(1, -49));
    hits.push_back(hit(1, 51));
    auto quads = enumerateS1234(tuples, hits);
    CHECK(quads.size() == 2);
    CHECK((quads.front().indices == std::array<int, 4>{6, 0, 1, 2}));
    CHECK((quads.back().indices == std::array<int, 4>{7, 0, 1, 2}));
    tuples.push_back(tuples.front());
    CHECK(enumerateS1234(tuples, hits).size() == 2);
    hits.push_back(hit(1, -48)); // Distinct index, identical time and zero PE.
    CHECK(enumerateS1234(tuples, hits).size() == 3);
    CHECK(mergeS1234(enumerateS1234(tuples, hits)).size() == 1);
}

void testComponents()
{
    const std::vector<Coincidence<4>> quads{
        {{0, 1, 2, 3}, {0, 0, 0, 0}},
        {{4, 5, 6, 7}, {25, 100, 100, 100}},
        {{8, 9, 10, 11}, {50, 200, 200, 200}},
        {{12, 13, 14, 15}, {500, 500, 500, 500}},
        {{16, 17, 18, 15}, {1000, 1000, 1000, 1000}},
        // Cross-sector index/time coincidences do not connect.
        {{3, 0, 1, 2}, {2000, 2000, 2000, 2000}}};
    const auto components = mergeS1234(quads);
    CHECK(components.size() == 3);
    CHECK(components[0] == std::vector<int>({0, 1, 2}));
    CHECK(components[1] == std::vector<int>({3, 4}));
    CHECK(components[2] == std::vector<int>({5}));
    std::vector<int> visits(quads.size());
    for (const auto& component : components)
        for (int member : component) ++visits.at(member);
    CHECK(std::all_of(visits.begin(), visits.end(), [](int n) { return n == 1; }));
    CHECK(mergeS1234({}).empty());
    CHECK(mergeS1234({{{0, 1, 2, 3}, {0, 0, 0, 0}},
                       {{4, 5, 6, 7}, {26, 26, 26, 26}}}).size() == 2);
}

bool parse(std::initializer_list<const char*> args)
{
    std::vector<char*> argv;
    for (const auto* arg : args) argv.push_back(const_cast<char*>(arg));
    return parseArguments(argv.size(), argv.data());
}

std::vector<Coincidence<3>> qualified(const Hits& hits)
{
    std::vector<Coincidence<3>> selected;
    for (const auto& tuple : enumerateS234(hits))
        if (configuredTrackQualityRecord(tupleCandidate(tuple), hits, {}).trackQualityPass)
            selected.push_back(tuple);
    return selected;
}

void testQualityAndCLI()
{
    CHECK(parse({"test", "--distance-mm", "300", "--free-rms", "1.5"}));
    auto hits = triplet(250);
    hits.push_back(hit(1, 1));
    hits.push_back(hit(2, 0, 300)); // Degenerate S2/S4; shares S3/S4 with valid tuple.
    const auto raw = enumerateS1234(enumerateS234(hits), hits);
    const auto selected = enumerateS1234(qualified(hits), hits);
    CHECK(raw.size() == 2 && selected.size() == 1);
    CHECK(mergeS1234(raw).size() == 1 && mergeS1234(selected).size() == 1);
    for (const auto& quad : selected)
        CHECK(std::any_of(raw.begin(), raw.end(), [&](const auto& q) {
            return q.indices == quad.indices;
        }));
    CHECK(s234ResidualMM(tupleCandidate(qualified(hits).front()), hits) > 100);
    CHECK(parse({"test", "--free-rms", "1.5"}));
    CHECK(qualified(triplet(250)).size() == 1); // No implicit nominal distance.
    auto badTiming = triplet(250);
    badTiming[1].time = 10;
    badTiming.push_back(hit(1, 1));
    CHECK(enumerateS1234(enumerateS234(badTiming), badTiming).size() == 1);
    CHECK(qualified(badTiming).empty());
    CHECK(parse({"test"}));
    CHECK(qualified(triplet(250)).empty());
    bool rejected = false;
    try { parse({"test", "--spatial-chi2-ndof", "100"}); }
    catch (const std::invalid_argument&) { rejected = true; }
    CHECK(rejected);
    CHECK(parse({"test", "--spatial-chi2-ndof", "100",
                 "--s2-long-axis", "x", "--s3-long-axis", "y",
                 "--s4-long-axis", "z"}));
    CHECK(qualified(triplet()).size() == 1);
    CHECK(parse({"test", "--distance-mm", "300", "--free-rms", "1.5"}));
}

std::string read(const std::string& path)
{
    std::ifstream input(path);
    return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

void testEventLoopAndOutputs()
{
    initializeThresholds();
    initializeS1Histograms();
    modeS23.aggregateOnly = modeS234.aggregateOnly = true;
    initializeMode(modeS23);
    initializeMode(modeS234);
    slotDiagnostics.resize(2);
    combinationSlots.resize(2);
    efficiency(0, 3, 4, 5, {});
    auto hits = triplet(250);
    hits.push_back(hit(1, 1));
    hits.push_back(hit(2, 0, 300));
    efficiency(1, 7, 4, 5, hits);
    const auto& quality = combinationSlots[1].s1234.events.front();
    CHECK((quality.counts[0] == std::array<long long, 2>{2, 1}));
    CHECK((quality.counts[1] == std::array<long long, 2>{1, 1}));
    auto overflow = triplet();
    for (int i = 0; i < 21; ++i) overflow.push_back(hit(1, 1));
    efficiency(0, 9, 4, 5, overflow);
    // Twenty independent time-separated quadruples also overflow unique multiplicity.
    Hits separate;
    for (int i = 0; i < 20; ++i) {
        const float t = i * 200;
        separate.push_back(hit(1, t));
        separate.push_back(hit(2, t, -300));
        separate.push_back(hit(3, t + 1));
        separate.push_back(hit(4, t + 2, 300));
    }
    efficiency(1, 10, 4, 5, separate);
    const auto directory = std::filesystem::temp_directory_path() /
        ("efficiency_s1234_test_" + std::to_string(getpid()));
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup()
        {
            std::error_code ignored;
            std::filesystem::remove_all(path, ignored);
        }
    } cleanup{directory};
    selectionOptions.outputDir = directory.string();
    std::filesystem::create_directories(directory);
    writeS1234Multiplicity();
    for (const auto* family : {"noTrkQual", "trkQual"}) {
        const auto stem = (directory / (std::string("S1234_") + family + "_multiplicity")).string();
        CHECK(std::filesystem::file_size(stem + ".pdf") > 0);
        TFile output((stem + ".root").c_str(), "READ");
        auto* all = output.Get<TH1D>("allCombinations");
        auto* unique = output.Get<TH1D>("uniqueComponents");
        CHECK(all && unique);
        if (!all || !unique) continue;
        CHECK(all->GetEntries() == 4 && unique->GetEntries() == 4);
        CHECK(all->GetBinContent(1) == 1 && all->GetBinContent(21) == 2);
        CHECK(unique->GetBinContent(1) == 1 && unique->GetBinContent(2) == 2);
        CHECK(unique->GetBinContent(21) == 1);
        auto* bins = output.Get<TTree>("binCounts");
        auto* events = output.Get<TTree>("eventCounts");
        CHECK(bins && bins->GetEntries() == 42);
        CHECK(events && events->GetEntries() == 4);
        if (!bins || !events) continue;
        CHECK(std::string(bins->GetLeaf("events")->GetTypeName()) == "Long64_t");
        CHECK(std::string(events->GetLeaf("allCombinations")->GetTypeName()) == "Long64_t");
        Long64_t raw = -1, merged = -1, count = -1;
        Int_t event = -1;
        events->SetBranchAddress("event", &event);
        events->SetBranchAddress("allCombinations", &raw);
        events->SetBranchAddress("uniqueComponents", &merged);
        std::ostringstream expectedEvents;
        expectedEvents << "run,subrun,event,allCombinations,uniqueComponents,allMinusUnique\n";
        for (int i = 0; i < 4; ++i) {
            events->GetEntry(i);
            CHECK((event == std::array<int, 4>({3, 7, 9, 10})[i]));
            if (event == 3) CHECK(raw == 0 && merged == 0);
            if (event == 7) CHECK(raw == (std::string(family) == "trkQual" ? 1 : 2));
            expectedEvents << "4,5," << event << ',' << raw << ',' << merged << ','
                           << raw - merged << '\n';
        }
        CHECK(read(stem + "_events.csv") == expectedEvents.str());
        bins->SetBranchAddress("events", &count);
        std::ostringstream expectedBins;
        expectedBins << "mode,bin,multiplicity,overflow,events\n";
        for (int i = 0; i < 42; ++i) {
            bins->GetEntry(i);
            const int n = i % 21;
            const auto* hist = i < 21 ? all : unique;
            CHECK(count == hist->GetBinContent(n + 1));
            expectedBins << (i < 21 ? "allCombinations" : "uniqueComponents")
                         << ',' << n + 1 << ',' << n << ',' << (n == 20) << ',' << count << '\n';
        }
        CHECK(read(stem + ".csv") == expectedBins.str());
    }
}
}

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    testAssociation();
    testComponents();
    testQualityAndCLI();
    testEventLoopAndOutputs();
    if (failures) return 1;
    std::cout << "S1234 tests passed\n";
    return 0;
}
