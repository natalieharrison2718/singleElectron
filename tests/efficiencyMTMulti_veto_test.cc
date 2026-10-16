// Synthetic S234 geometric-acceptance and conditional S1 veto output checks.
#define EFFICIENCY_V5_NO_MAIN
#include "../src/efficiencyMTMulti.cc"
#include <TLeaf.h>
#include <unistd.h>

namespace {
namespace fs = std::filesystem;
int failures = 0;
#define CHECK(condition) \
    do { if (!(condition)) { ++failures; \
        std::cerr << "FAILED line " << __LINE__ << ": " #condition "\n"; } } while (false)

std::vector<std::string> columns(const std::string& row)
{
    std::istringstream stream(row);
    std::vector<std::string> result;
    std::string value;
    while (std::getline(stream, value, ',')) result.push_back(value);
    return result;
}

void checkOutputs(long long total, long long retained, long long passes)
{
    s234Stability = S234Stability{};
    auto& quality = s234Stability.trackQuality;
    quality.total = total;
    quality.passNominal = retained;
    quality.passScan.fill(retained);
    s234Stability.reference.retained = total;
    for (auto& scan : s234Stability.scan) {
        scan.retained = retained;
        scan.pass[0] = passes;
    }
    modeS234.totalCandidates = retained;
    modeS234.passCombined.front() = passes;
    writeS234TrackQuality();

    std::ifstream csv(plotPath("S234_trackQualityEfficiency.csv"));
    std::string row;
    std::getline(csv, row);
    const auto header = columns(row);
    const std::vector<std::string> original{
        "selection", "residual_cut_mm", "is_nominal", "total_valid_unambiguous",
        "passed", "failed", "efficiency", "binomial_error", "cp68_lower", "cp68_upper"};
    CHECK(header.size() == 20);
    CHECK(std::equal(original.begin(), original.end(), header.begin()));
    for (const char* field : {"veto_efficiency", "veto_inefficiency",
                             "veto_efficiency_cp68_lower", "veto_inefficiency_cp68_upper"})
        CHECK(std::find(header.begin(), header.end(), field) != header.end());
    std::size_t rows = 0;
    while (std::getline(csv, row)) {
        const auto c = columns(row);
        CHECK(c.size() == header.size());
        if (c.size() != 20) continue;
        CHECK(std::stoll(c[3]) == total);
        CHECK(std::stoll(c[4]) == retained);
        CHECK(std::stoll(c[5]) == total - retained);
        CHECK(std::stoll(c[10]) == retained);
        CHECK(std::stoll(c[11]) == passes);
        CHECK(std::stoll(c[12]) == retained - passes);
        if (total > 0) CHECK(std::stod(c[6]) == static_cast<double>(retained) / total);
        else CHECK(std::isnan(std::stod(c[6])));
        if (retained > 0) {
            const double efficiency = static_cast<double>(passes) / retained;
            CHECK(std::stod(c[13]) == efficiency);
            CHECK(std::abs(std::stod(c[14]) - static_cast<double>(retained - passes) /
                           retained) < 1e-15);
            CHECK(std::stod(c[13]) + std::stod(c[14]) == 1.0);
            CHECK(std::stod(c[16]) ==
                  TEfficiency::ClopperPearson(retained, passes, INEFFICIENCY_CL, false));
            CHECK(std::stod(c[17]) ==
                  TEfficiency::ClopperPearson(retained, passes, INEFFICIENCY_CL, true));
            CHECK(std::stod(c[18]) == 1.0 - std::stod(c[17]));
            CHECK(std::stod(c[19]) == 1.0 - std::stod(c[16]));
            CHECK(std::stod(c[16]) <= efficiency && std::stod(c[17]) >= efficiency);
        } else {
            for (std::size_t i = 13; i < c.size(); ++i) CHECK(std::isnan(std::stod(c[i])));
        }
        ++rows;
    }
    CHECK(rows == S234_DISTANCE_SCAN_MM.size() + 1);

    TFile root(plotPath("S234_trackQualityEfficiency.root").c_str());
    auto* tree = root.Get<TTree>("trackQualityCounts");
    CHECK(tree && tree->GetEntries() == static_cast<Long64_t>(rows));
    if (tree) {
        for (std::size_t i = 10; i < header.size(); ++i) CHECK(tree->GetBranch(header[i].c_str()));
        tree->GetEntry(0);
        CHECK(tree->GetLeaf("total")->GetValueLong64() == total);
        CHECK(tree->GetLeaf("passes")->GetValueLong64() == retained);
        CHECK(tree->GetLeaf("veto_total_retained")->GetValueLong64() == retained);
        CHECK(tree->GetLeaf("veto_passed")->GetValueLong64() == passes);
        CHECK(tree->GetLeaf("veto_failed")->GetValueLong64() == retained - passes);
        const double efficiency = tree->GetLeaf("veto_efficiency")->GetValue();
        if (retained > 0) CHECK(efficiency == static_cast<double>(passes) / retained);
        else CHECK(std::isnan(efficiency));
    }
    CHECK(fs::file_size(plotPath("S234_trackQualityEfficiency.pdf")) > 0);
}
} // namespace

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    initializeThresholds();
    const auto previous = fs::current_path();
    const auto base = fs::temp_directory_path() /
        ("efficiency_veto_test_" + std::to_string(getpid()));
    fs::create_directories(base / "run" / "dir");
    fs::create_directories(base / "plots" / "efficiency");
    fs::current_path(base / "run" / "dir");
    checkOutputs(4, 3, 2);
    checkOutputs(4, 3, 3);
    checkOutputs(4, 3, 0);
    checkOutputs(4, 0, 0);
    checkOutputs(0, 0, 0);
    s234Stability.scan.front().pass[0] = 1;
    bool threw = false;
    try { writeS234TrackQuality(); }
    catch (const std::runtime_error&) { threw = true; }
    CHECK(threw);
    fs::current_path(previous);
    fs::remove_all(base);
    if (failures) return 1;
    std::cout << "All S234 veto output checks passed\n";
}
