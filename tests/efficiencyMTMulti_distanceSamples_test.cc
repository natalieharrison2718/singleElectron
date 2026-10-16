// Synthetic, data-free checks of the S234 inefficiency-vs-PE samples
// (no distance cut and strict d < S234_STRICT_DISTANCE_CUT_MM), the legacy
// inclusive nominal selection, S23, and macros/plot_s234_combined_layers.C.
// Build using the existing ROOT test convention:
// g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
//   tests/efficiencyMTMulti_distanceSamples_test.cc $(root-config --libs) \
//   -o /tmp/efficiency_samples_test && /tmp/efficiency_samples_test
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"
#include "../macros/plot_s234_combined_layers.C"
#include <unistd.h>

namespace {
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

namespace fs = std::filesystem;

// S2, S3 (offset by `residual` from the S2-S4 line), S4, and optionally one
// time-compatible S1 coincidence with per-layer/side PEs depending on k.
Hits eventHits(double residual, int k, bool withS1)
{
    Hits hits(withS1 ? 4 : 3);
    for (int i = 0; i < 3; ++i) {
        hits[i].sectorType = i + 2;
        hits[i].pos = XYZVectorF((i - 1) * 300, i == 1 ? residual : 0, 0);
        hits[i].time = i;
    }
    if (withS1) {
        hits[3].sectorType = 1;
        hits[3].time = 1;
        hits[3].PEs = 0;
        for (int j = 0; j < 2 * N_LAYERS; ++j) {
            hits[3].sidePEsPerLayer[j] = 6 + (k * 37 + j * 23) % 130;
        }
    }
    return hits;
}

// Independent restatement of the response definitions for one S1 hit.
struct Expected {
    long long total = 0;
    std::array<long long, N_KEYS> nominal{}, side0{}, side1{};
    std::array<std::array<long long, N_KEYS>, N_LAYERS> layer{};

    void add(const Hits& hits)
    {
        ++total;
        if (hits.size() < 4) return; // no S1: fails everything
        const auto& pe = hits[3].sidePEsPerLayer;
        for (int i = 0; i < N_KEYS; ++i) {
            std::array<int, 2> n{};
            bool anyLayer[N_LAYERS]{};
            for (int l = 0; l < N_LAYERS; ++l) {
                for (int s = 0; s < 2; ++s) {
                    const bool pass = pe[2 * l + s] >= keyList[i];
                    n[s] += pass;
                    anyLayer[l] = anyLayer[l] || pass;
                }
                layer[l][i] += anyLayer[l];
            }
            side0[i] += n[0] >= MIN_LAYERS;
            side1[i] += n[1] >= MIN_LAYERS;
            nominal[i] += n[0] >= MIN_LAYERS || n[1] >= MIN_LAYERS;
        }
    }

    bool matches(const ResponseCounts& counts) const
    {
        if (counts.totalCandidates != total) return false;
        for (int i = 0; i < N_KEYS; ++i) {
            if (counts.passCombined[i] != nominal[i] || counts.passSide0[i] != side0[i] ||
                counts.passSide1[i] != side1[i]) return false;
            for (int l = 0; l < N_LAYERS; ++l) {
                if (counts.passLayer[l][0][i] != layer[l][i]) return false;
            }
        }
        return true;
    }
};

bool monotone(const ResponseCounts& counts)
{
    const auto arrays = countArrays(counts);
    for (std::size_t a = 0; a < arrays.size(); ++a) {
        const bool isFail = a >= 3 && a < 6;
        for (int i = 1; i < N_KEYS; ++i) {
            const auto previous = (*arrays[a])[i - 1], current = (*arrays[a])[i];
            if (isFail ? current < previous : current > previous) return false;
            if (current < 0 || current > counts.totalCandidates) return false;
        }
    }
    return true;
}

std::vector<std::string> lines(const std::string& path)
{
    std::ifstream input(path);
    std::vector<std::string> result;
    std::string line;
    while (std::getline(input, line)) result.push_back(line);
    return result;
}

void resetState()
{
    static_cast<ResponseCounts&>(modeS23) = ResponseCounts{};
    static_cast<ResponseCounts&>(modeS234) = ResponseCounts{};
    s234Samples = S234ResponseSamples{};
    s234Stability = S234Stability{};
    slotDiagnostics.clear();
}

void writeAll()
{
    finishMode(modeS23);
    finishMode(modeS234, false);
    writeS234ResponseSamples();
    writeS234Stability();
    writeS234TrackQuality();
}

bool nonEmpty(const std::string& path)
{
    return fs::exists(path) && fs::file_size(path) > 0;
}

// Writes a copy of `input` without the sampleSelection tree (pre-metadata layout).
void writeLegacyCopy(const std::string& input, const std::string& output)
{
    TFile in(input.c_str());
    auto* tree = in.Get<TTree>("inefficiency");
    TFile out(output.c_str(), "RECREATE");
    auto* copy = tree->CloneTree(-1);
    copy->Write();
    out.Close();
    in.Close();
}

void testSamples(const fs::path& base)
{
    resetState();
    initializeS1Histograms();
    initializeMode(modeS23);
    initializeMode(modeS234);
    slotDiagnostics.resize(2);

    // Below, exactly at, and above the 100 mm boundary, plus far tails.
    const std::vector<double> residuals{0, 50, 99.999, 100, 100.001, 250, 1000, 100, 30, 400};
    Expected noCut, strict, boundary, legacy, s23;
    for (std::size_t k = 0; k < residuals.size(); ++k) {
        const bool withS1 = k % 4 != 3;
        const auto hits = eventHits(residuals[k], static_cast<int>(k), withS1);
        efficiency(k % 2, static_cast<int>(k), 1, 2, hits);
        const double d = slotDiagnostics[k % 2].s234.back().residualMM;
        noCut.add(hits);
        s23.add(hits); // one S2/S3 pair per event, same S1 window
        if (d < 100.0) strict.add(hits);
        if (d == 100.0) boundary.add(hits);
        if (d <= 100.0) legacy.add(hits);
    }
    // Excluded from every sample: ambiguous (two S2) and degenerate S2 == S4.
    {
        auto hits = eventHits(10, 0, true);
        hits.push_back(hits[0]);
        hits.back().pos = XYZVectorF(-300, 5, 0);
        efficiency(0, 100, 1, 2, hits);
        s23.add(hits); // both S2/S3 pairs merge into one S23 candidate
        auto degenerate = eventHits(0, 1, true);
        degenerate[2].pos = degenerate[0].pos;
        efficiency(1, 101, 1, 2, degenerate);
        s23.add(degenerate);
    }
    CHECK(slotDiagnostics[0].s234.size() + slotDiagnostics[1].s234.size() == residuals.size() + 2);
    aggregateDiagnostics();

    const auto& samples = s234Samples;
    CHECK(samples.noCut.totalCandidates == 10);
    CHECK(samples.distanceCut.totalCandidates == 4); // 0, 50, 99.999, 30
    CHECK(samples.boundary.totalCandidates == 2);    // exactly 100 twice
    CHECK(samples.aboveCut == 4);
    CHECK(modeS234.totalCandidates == 6);            // legacy inclusive d <= 100
    CHECK(s234Stability.reference.retained == 10);
    CHECK(s234Stability.ambiguous == 1 && s234Stability.degenerateEndpoints == 1);
    CHECK(noCut.matches(samples.noCut));
    CHECK(strict.matches(samples.distanceCut));
    CHECK(boundary.matches(samples.boundary));
    CHECK(legacy.matches(modeS234));
    CHECK(s23.matches(modeS23));
    for (const ResponseCounts* counts :
         {static_cast<const ResponseCounts*>(&samples.noCut),
          static_cast<const ResponseCounts*>(&samples.distanceCut),
          static_cast<const ResponseCounts*>(&samples.boundary),
          static_cast<const ResponseCounts*>(&modeS234),
          static_cast<const ResponseCounts*>(&modeS23)}) {
        CHECK(monotone(*counts));
    }
    // Strict subset of no-cut; legacy inclusive = strict + exact boundary.
    const auto strictArrays = countArrays(samples.distanceCut);
    const auto noCutArrays = countArrays(samples.noCut);
    const auto boundaryArrays = countArrays(samples.boundary);
    const auto legacyArrays = countArrays(modeS234);
    for (std::size_t a = 0; a < strictArrays.size(); ++a) {
        for (int i = 0; i < N_KEYS; ++i) {
            CHECK((*strictArrays[a])[i] <= (*noCutArrays[a])[i]);
            CHECK((*legacyArrays[a])[i] == (*strictArrays[a])[i] + (*boundaryArrays[a])[i]);
        }
    }
    // Sanity: thresholds actually separate the samples' responses.
    CHECK(samples.noCut.passCombined.front() > samples.noCut.passCombined.back());

    writeAll(); // includes the legacy-diagnostic reconciliation checks

    // Legacy failure dumps only (d <= 100); no-cut tail failures are not dumped.
    {
        TFile debug(plotPath("ineffEvents_S234.root").c_str());
        auto* tree = debug.Get<TTree>("ineffEventsS234");
        CHECK(tree && tree->GetEntries() == 3 * modeS234.failCombined.front());
    }

    const std::string noCutRoot = plotPath("S234_inefficiencyVsPE.root");
    const std::string strictRoot = plotPath("S234_distanceLT100mm_inefficiencyVsPE.root");
    struct FileCase { std::string path, prefix, tag; long long total; bool cut; };
    for (const auto& file : {FileCase{noCutRoot, "S234", "no_distance_cut", 10, false},
                             FileCase{strictRoot, "S234_distanceLT100mm",
                                      "distance_lt_100_mm", 4, true}}) {
        TFile root(file.path.c_str());
        auto* tree = root.Get<TTree>("inefficiency");
        CHECK(tree && tree->GetEntries() == static_cast<Long64_t>(N_KEYS) * 18);
        if (tree) {
            std::string* mode = nullptr;
            Long64_t total = 0;
            tree->SetBranchAddress("mode", &mode);
            tree->SetBranchAddress("total", &total);
            for (Long64_t e = 0; e < tree->GetEntries(); ++e) {
                tree->GetEntry(e);
                CHECK(*mode == file.prefix && total == file.total);
            }
            tree->ResetBranchAddresses();
            delete mode;
        }
        for (const char* graph : {"_single_layer_layer0_combined_OR",
                                  "_nominal_at_least_3_of_4_combined_OR",
                                  "_single_layer_layer3_combined_OR_zeroFailureUpperLimit"}) {
            CHECK(root.Get((file.prefix + graph).c_str()));
        }
        auto* meta = root.Get<TTree>("sampleSelection");
        CHECK(meta && meta->GetEntries() == 1);
        if (meta) {
            Bool_t enabled = !file.cut, inclusive = true, qCut = true, timingCut = true;
            Double_t cutMM = 0;
            Long64_t metaTotal = -1, boundaryCount = -1, legacyCount = -1, reference = -1;
            meta->SetBranchAddress("distanceCutEnabled", &enabled);
            meta->SetBranchAddress("distanceCutInclusive", &inclusive);
            meta->SetBranchAddress("distanceCutMM", &cutMM);
            meta->SetBranchAddress("lineFitQCutApplied", &qCut);
            meta->SetBranchAddress("timingFitCutApplied", &timingCut);
            meta->SetBranchAddress("totalCandidates", &metaTotal);
            meta->SetBranchAddress("candidatesAtBoundaryDistance", &boundaryCount);
            meta->SetBranchAddress("legacyInclusiveNominalCandidates", &legacyCount);
            meta->SetBranchAddress("noCutReferenceCandidates", &reference);
            meta->GetEntry(0);
            CHECK(enabled == file.cut && !inclusive && !qCut && !timingCut);
            CHECK(file.cut ? cutMM == 100.0 : std::isnan(cutMM));
            CHECK(metaTotal == file.total && boundaryCount == 2 && legacyCount == 6 &&
                  reference == 10);
            meta->ResetBranchAddresses();
        }
        root.Close();
        const auto csv = lines(file.path.substr(0, file.path.size() - 5) + ".csv");
        CHECK(csv.size() == 1 + static_cast<std::size_t>(N_KEYS) * 18);
        CHECK(!csv.empty() && csv.front().find(",plotted_as,sample_selection") != std::string::npos);
        if (csv.size() > 1) {
            CHECK(csv[1].rfind(file.prefix + ",", 0) == 0);
            CHECK(csv[1].size() > file.tag.size() &&
                  csv[1].compare(csv[1].size() - file.tag.size(), file.tag.size(), file.tag) == 0);
        }
        const auto notes = lines(file.path.substr(0, file.path.size() - 5) + ".txt");
        CHECK(notes.size() > 3 && notes[1].find("Sample selection:") == 0);
        for (const char* pdf : {"_inefficiencyVsPE_atLeast3of4_logy.pdf",
                                "_inefficiencyVsPE_singleLayer_logy.pdf"}) {
            CHECK(nonEmpty(plotPath(file.prefix + pdf)));
        }
    }

    // S23 output layout is unchanged: no metadata tree, original CSV header/notes.
    {
        TFile s23Root(plotPath("S23_inefficiencyVsPE.root").c_str());
        CHECK(s23Root.Get<TTree>("inefficiency") && !s23Root.Get("sampleSelection"));
        const auto csv = lines(plotPath("S23_inefficiencyVsPE.csv"));
        CHECK(!csv.empty() && csv.front() ==
              "mode,selection_type,required_layers,layer_index,side,pe_threshold,total,passes,"
              "failures,efficiency,inefficiency,inefficiency_cp68_lower,inefficiency_cp68_upper,"
              "efficiency_cp68_lower,efficiency_cp68_upper,plotted_as");
        const auto notes = lines(plotPath("S23_inefficiencyVsPE.txt"));
        CHECK(notes.size() > 1 && notes[1].find("Denominator for every series: the ") == 0 &&
              notes[1].find("used by the existing efficiency") != std::string::npos);
    }

    // Deliberate inconsistency must be rejected.
    ++s234Samples.distanceCut.totalCandidates;
    bool threw = false;
    try { validateS234ResponseSamples(); } catch (const std::runtime_error&) { threw = true; }
    CHECK(threw);
    --s234Samples.distanceCut.totalCandidates;

    // Plot macro: both new files, default and explicit output stems.
    CHECK(plot_s234_combined_layers(noCutRoot.c_str()) == 0);
    const std::string noCutStem = noCutRoot.substr(0, noCutRoot.size() - 5) + "_combinedLayers";
    CHECK(nonEmpty(noCutStem + ".pdf") && nonEmpty(noCutStem + ".png"));
    const std::string strictStem = (base / "out" / "strict_layers").string();
    CHECK(plot_s234_combined_layers(strictRoot.c_str(), (strictStem + ".pdf").c_str()) == 0);
    CHECK(nonEmpty(strictStem + ".pdf") && nonEmpty(strictStem + ".png"));
    // Metadata present: an override is ignored, never contradicts the file.
    CHECK(plot_s234_combined_layers(strictRoot.c_str(), (strictStem + "_o").c_str(),
                                    "ignored label", false) == 0);

    // Legacy file without metadata: plotted, labelled unknown or caller label.
    const std::string legacyRoot = (base / "legacy" / "S234_inefficiencyVsPE.root").string();
    fs::create_directories(base / "legacy");
    writeLegacyCopy(noCutRoot, legacyRoot);
    CHECK(plot_s234_combined_layers(legacyRoot.c_str()) == 0);
    CHECK(nonEmpty((base / "legacy" / "S234_inefficiencyVsPE_combinedLayers.png").string()));
    CHECK(plot_s234_combined_layers(legacyRoot.c_str(), (base / "legacy" / "labelled").c_str(),
                                    "Legacy d <= 100 mm (inclusive)") == 0);

    // Schema/consistency violations are rejected.
    CHECK(plot_s234_combined_layers((base / "missing.root").c_str()) == 1);
    CHECK(plot_s234_combined_layers(base.c_str()) == 1);
    CHECK(plot_s234_combined_layers(plotPath("S234_distanceStability.root").c_str()) == 1);
    {
        const std::string bad = (base / "bad.root").string();
        TFile in(noCutRoot.c_str());
        auto* tree = in.Get<TTree>("inefficiency");
        TFile out(bad.c_str(), "RECREATE");
        auto* copy = tree->CloneTree(0);
        Long64_t total = 0, passes = 0, failCount = 0;
        tree->SetBranchAddress("total", &total);
        tree->SetBranchAddress("passes", &passes);
        tree->SetBranchAddress("failures", &failCount);
        copy->SetBranchAddress("total", &total);
        copy->SetBranchAddress("passes", &passes);
        copy->SetBranchAddress("failures", &failCount);
        for (Long64_t e = 0; e < tree->GetEntries(); ++e) {
            tree->GetEntry(e);
            if (e == 5) { ++total; ++passes; } // different denominator in one row
            copy->Fill();
        }
        copy->Write();
        out.Close();
        in.Close();
        CHECK(plot_s234_combined_layers(bad.c_str()) == 1);
    }
}

void testEmptySamples()
{
    resetState();
    slotDiagnostics.resize(1);
    aggregateDiagnostics();
    CHECK(s234Samples.noCut.totalCandidates == 0 &&
          s234Samples.distanceCut.totalCandidates == 0);
    writeS234ResponseSamples();
    for (const char* prefix : {"S234", "S234_distanceLT100mm"}) {
        const std::string path = plotPath(std::string(prefix) + "_inefficiencyVsPE.root");
        TFile root(path.c_str());
        auto* tree = root.Get<TTree>("inefficiency");
        CHECK(tree && tree->GetEntries() == static_cast<Long64_t>(N_KEYS) * 18);
        root.Close();
        const auto csv = lines(path.substr(0, path.size() - 5) + ".csv");
        CHECK(csv.size() > 1 && csv[1].find("omitted_no_candidates") != std::string::npos);
        CHECK(plot_s234_combined_layers(path.c_str()) == 0);
    }
}
} // namespace

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    initializeThresholds();
    const auto previous = fs::current_path();
    const fs::path base = fs::temp_directory_path() /
        ("s234_samples_" + std::to_string(getpid()));
    fs::create_directories(base / "run" / "dir");
    fs::create_directories(base / "plots" / "efficiency");
    fs::current_path(base / "run" / "dir");
    try {
        testSamples(base);
        testEmptySamples();
    } catch (const std::exception& error) {
        ++failures;
        std::cerr << "Unexpected exception: " << error.what() << '\n';
    }
    fs::current_path(previous);
    fs::remove_all(base);
    if (failures) return 1;
    std::cout << "All S234 distance-sample checks passed\n";
}
