#include <ROOT/RDataFrame.hxx>
#include <ROOT/RDFHelpers.hxx>

#include <TChain.h>
#include <TFile.h>
#include <TTree.h>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

#include "EventWide2025.hh"

using json = nlohmann::json;
using namespace mu2e;

struct Job {
  std::string inputSpec;
  std::string inTree;
  std::string outFile;
  std::string outTree;
  std::string selection;
  std::string trackType;
};

struct OutputConfig {
  std::string selection;
  std::vector<std::string> outputVariables;
  std::string inTree = "EventNtuple/ntuple";
  std::string outTree = "outTree";
  std::string trackType = "electron";
};

struct OutputRow {
  int run = 0;
  int subrun = 0;
  int event = 0;

  float trkfit_mom_R = 0.0f;
  float trkquality = 0.0f;
  float trkpid_score = 0.0f;
  float t0err = 0.0f;
  float lh_tandip = 0.0f;
  float trkfit_time = 0.0f;
  float min_dT = -9999.0f;
  float absolute_min_dT = -9999.0f;
  float lh_d0 = 0.0f;

  int nhits = 0;
  int NST = 0;
  int NOPA = 0;
  int TSDA = 0;
  int nactive = 0;
  int pdg_parent = 0;
};

struct CutflowCounter {
  ULong64_t nEvents = 0;
  ULong64_t nTracksTotal = 0;
  ULong64_t nTracksSelected = 0;
  ULong64_t nTracksPassNST = 0;
  ULong64_t nTracksPassNST_NOPA = 0;
  ULong64_t nTracksPassNST_NOPA_TSDA = 0;
};

static inline std::string trim(const std::string& value) {
  const auto begin = value.find_first_not_of(" \t\r\n");
  if (begin == std::string::npos) return "";
  const auto end = value.find_last_not_of(" \t\r\n");
  return value.substr(begin, end - begin + 1);
}

static bool ends_with(
    const std::string& value,
    const std::string& suffix)
{
  return value.size() >= suffix.size() &&
         value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0;
}

static void add_files_from_txt(
    TChain& chain,
    const std::string& textFile)
{
  std::ifstream input(textFile);
  if (!input) {
    throw std::runtime_error("Cannot open file list: " + textFile);
  }

  std::string line;
  std::size_t nAdded = 0;

  while (std::getline(input, line)) {
    line = trim(line);
    if (line.empty() || line.front() == '#') continue;

    const int added = chain.Add(line.c_str());
    if (added > 0) {
      nAdded += static_cast<std::size_t>(added);
    } else {
      std::cerr << "[WARN] No files matched: " << line << "\n";
    }
  }

  if (nAdded == 0) {
    throw std::runtime_error("No files were added from: " + textFile);
  }

  std::cout << "[INFO] " << textFile << " -> " << nAdded << " files\n";
}

static void add_input_spec(
    TChain& chain,
    const std::string& inputSpec)
{
  if (ends_with(inputSpec, ".txt")) {
    add_files_from_txt(chain, inputSpec);
    return;
  }

  const int added = chain.Add(inputSpec.c_str());
  if (added <= 0) {
    throw std::runtime_error("No files matched: " + inputSpec);
  }

  std::cout << "[INFO] input spec '" << inputSpec << "' -> " << added << " file(s)\n";
}

static OutputConfig read_config(const std::string& configPath) {
  std::ifstream input(configPath);
  if (!input) {
    throw std::runtime_error("Cannot open config JSON: " + configPath);
  }

  json document;
  input >> document;

  OutputConfig config;
  config.selection = document.at("selection").get<std::string>();
  config.outputVariables = document.at("output_variables").get<std::vector<std::string>>();

  if (document.contains("in_tree")) {
    config.inTree = document.at("in_tree").get<std::string>();
  }
  if (document.contains("out_tree")) {
    config.outTree = document.at("out_tree").get<std::string>();
  }
  if (document.contains("track_type")) {
    config.trackType = document.at("track_type").get<std::string>();
  }

  return config;
}

static std::vector<std::string> deduplicate_keep_order(
    const std::vector<std::string>& input)
{
  std::vector<std::string> output;
  output.reserve(input.size());

  std::unordered_set<std::string> seen;
  for (const auto& variable : input) {
    if (seen.insert(variable).second) {
      output.push_back(variable);
    } else {
      std::cerr << "[WARN] duplicate output variable dropped: " << variable << "\n";
    }
  }
  return output;
}

static void validate_variables(const std::vector<std::string>& variables) {
  static const std::unordered_set<std::string> allowed = {
      "trkfit_mom_R",
      "trkquality",
      "trkpid_score",
      "t0err",
      "lh_tandip",
      "trkfit_time",
      "nhits",
      "min_dT",
      "absolute_min_dT",
      "NST",
      "NOPA",
      "TSDA",
      "lh_d0",
      "nactive",
      "pdg_parent"};

  for (const auto& variable : variables) {
    if (!allowed.count(variable)) {
      throw std::runtime_error("Unknown output variable: " + variable);
    }
  }
}

static OutputRow make_output_row(
    int run,
    int subrun,
    int event,
    const mu2e::TrackEvent& track,
    const std::vector<mu2e::CrvHitInfoReco>& crvHits,
    bool needMinDT,
    bool needAbsoluteMinDT)
{
  OutputRow row;

  row.run = run;
  row.subrun = subrun;
  row.event = event;

  row.trkfit_mom_R = track.get_trkfit_mom().R();
  row.trkquality = track.get_trkqual();
  row.trkpid_score = track.get_trkpid_score();
  row.t0err = track.get_lh_t0err();
  row.lh_tandip = track.get_loophelix_tanDip();
  row.trkfit_time = track.get_trkfit_time();
  row.lh_d0 = track.get_loophelix_d0();

  row.nhits = track.get_nhits0();
  row.NST = track.get_trk_nstup() + track.get_trk_nstdown();
  row.NOPA = track.get_trk_opainter();
  row.TSDA = track.get_trk_tsdainter();

  row.nactive = static_cast<int>(crvHits.size());
  row.pdg_parent = track.get_sim_pdg_parent();

  if ((needMinDT || needAbsoluteMinDT) && !crvHits.empty()) {
    mu2e::TrackEvent mutableTrack = track; // set_crv_min_dT needs non-const ref
    const float deltaT = set_crv_min_dT(mutableTrack, crvHits, track.get_trkfit_time());

    if (needMinDT) row.min_dT = deltaT;
    if (needAbsoluteMinDT) row.absolute_min_dT = std::abs(deltaT);
  }

  return row;
}

static void create_requested_branches(
    TTree& tree,
    const std::vector<std::string>& variables,
    OutputRow& row)
{
  tree.Branch("run", &row.run, "run/I");
  tree.Branch("subrun", &row.subrun, "subrun/I");
  tree.Branch("event", &row.event, "event/I");

  for (const auto& variable : variables) {
    if (variable == "trkfit_mom_R") {
      tree.Branch("trkfit_mom_R", &row.trkfit_mom_R, "trkfit_mom_R/F");
    } else if (variable == "trkquality") {
      tree.Branch("trkquality", &row.trkquality, "trkquality/F");
    } else if (variable == "trkpid_score") {
      tree.Branch("trkpid_score", &row.trkpid_score, "trkpid_score/F");
    } else if (variable == "t0err") {
      tree.Branch("t0err", &row.t0err, "t0err/F");
    } else if (variable == "lh_tandip") {
      tree.Branch("lh_tandip", &row.lh_tandip, "lh_tandip/F");
    } else if (variable == "trkfit_time") {
      tree.Branch("trkfit_time", &row.trkfit_time, "trkfit_time/F");
    } else if (variable == "min_dT") {
      tree.Branch("min_dT", &row.min_dT, "min_dT/F");
    } else if (variable == "absolute_min_dT") {
      tree.Branch("absolute_min_dT", &row.absolute_min_dT, "absolute_min_dT/F");
    } else if (variable == "lh_d0") {
      tree.Branch("lh_d0", &row.lh_d0, "lh_d0/F");
    } else if (variable == "nhits") {
      tree.Branch("nhits", &row.nhits, "nhits/I");
    } else if (variable == "NST") {
      tree.Branch("NST", &row.NST, "NST/I");
    } else if (variable == "NOPA") {
      tree.Branch("NOPA", &row.NOPA, "NOPA/I");
    } else if (variable == "TSDA") {
      tree.Branch("TSDA", &row.TSDA, "TSDA/I");
    } else if (variable == "nactive") {
      tree.Branch("nactive", &row.nactive, "nactive/I");
    } else if (variable == "pdg_parent") {
      tree.Branch("pdg_parent", &row.pdg_parent, "pdg_parent/I");
    }
  }
}

static void run_one(
    const Job& job,
    const std::vector<std::string>& requestedVariables)
{
  const auto variables = deduplicate_keep_order(requestedVariables);

  const bool needMinDT =
      std::find(variables.begin(), variables.end(), "min_dT") != variables.end();

  const bool needAbsoluteMinDT =
      std::find(variables.begin(), variables.end(), "absolute_min_dT") != variables.end();

  TChain chain(job.inTree.c_str());
  add_input_spec(chain, job.inputSpec);

  const Long64_t nEntries = chain.GetEntries();

  ROOT::RDataFrame dataframe(chain);
  auto rootNode = std::make_shared<ROOT::RDF::RNode>(dataframe);

  EventWide2025 eventWide(rootNode, job.trackType, job.selection);
  ROOT::RDF::RNode node = *eventWide.df_pass_multitrk_veto;

  const unsigned int nSlots =
      ROOT::IsImplicitMTEnabled() ? ROOT::GetThreadPoolSize() : 1U;

  std::vector<std::vector<OutputRow>> rowsBySlot(nSlots);
  std::vector<CutflowCounter> cutflowBySlot(nSlots);

  // Pre-reserve once per slot (avoid per-event reserve churn)
  const double rowsPerEventGuess = 0.6; // tune if desired
  const std::size_t totalRowsGuess = static_cast<std::size_t>(nEntries * rowsPerEventGuess);
  for (auto& rows : rowsBySlot) {
    rows.reserve(totalRowsGuess / nSlots + 2048);
  }

  node.ForeachSlot(
      [&](unsigned int slot,
          const int run,
          const int subrun,
          const int event,
          const std::vector<mu2e::TrackEvent>& allTracks,
          const mu2e::TrackEventIndices& selectedIndices,
          const std::vector<mu2e::CrvHitInfoReco>& crvHits) {
        auto& rows = rowsBySlot.at(slot);
        auto& cutflow = cutflowBySlot.at(slot);

        cutflow.nEvents += 1;
        cutflow.nTracksTotal += static_cast<ULong64_t>(allTracks.size());
        cutflow.nTracksSelected += static_cast<ULong64_t>(selectedIndices.size());

        for (const auto trackIndex : selectedIndices) {
          if (trackIndex >= allTracks.size()) continue;

          const auto& track = allTracks[trackIndex];

          const int NST = track.get_trk_nstup() + track.get_trk_nstdown();
          const int NOPA = track.get_trk_opainter();
          const int TSDA = track.get_trk_tsdainter();

          // hardcoded preselection
          if (NST <= 0) continue;
          cutflow.nTracksPassNST += 1;

          if (NOPA != 0) continue;
          cutflow.nTracksPassNST_NOPA += 1;

          if (TSDA != 0) continue;
          cutflow.nTracksPassNST_NOPA_TSDA += 1;

          rows.emplace_back(
              make_output_row(
                  run,
                  subrun,
                  event,
                  track,
                  crvHits,
                  needMinDT,
                  needAbsoluteMinDT));
        }
      },
      {"run",
       "subrun",
       "event",
       "tracksEvent",
       "tracksEvent_pass_multitrk_veto",
       "crvcoincs"});

  // compression level 1 = faster write for intermediate files
  TFile outputFile(job.outFile.c_str(), "RECREATE", "", 1);
  if (outputFile.IsZombie()) {
    throw std::runtime_error("Cannot create output file: " + job.outFile);
  }

  TTree outputTree(job.outTree.c_str(), job.outTree.c_str());
  OutputRow outputRow;
  create_requested_branches(outputTree, variables, outputRow);

  CutflowCounter total;
  for (std::size_t slot = 0; slot < rowsBySlot.size(); ++slot) {
    for (const auto& row : rowsBySlot[slot]) {
      outputRow = row;
      outputTree.Fill();
    }

    total.nEvents += cutflowBySlot[slot].nEvents;
    total.nTracksTotal += cutflowBySlot[slot].nTracksTotal;
    total.nTracksSelected += cutflowBySlot[slot].nTracksSelected;
    total.nTracksPassNST += cutflowBySlot[slot].nTracksPassNST;
    total.nTracksPassNST_NOPA += cutflowBySlot[slot].nTracksPassNST_NOPA;
    total.nTracksPassNST_NOPA_TSDA += cutflowBySlot[slot].nTracksPassNST_NOPA_TSDA;
  }

  outputFile.cd();
  outputTree.Write();
  outputFile.Close();

  std::cout << "[CUTFLOW] events seen: " << total.nEvents << "\n";
  std::cout << "[CUTFLOW] tracks in canonical tracksEvent: " << total.nTracksTotal << "\n";
  std::cout << "[CUTFLOW] tracks selected by multitrack veto: " << total.nTracksSelected << "\n";
  std::cout << "[CUTFLOW] tracks passing NST>0: " << total.nTracksPassNST << "\n";
  std::cout << "[CUTFLOW] tracks passing NST>0 && NOPA==0: " << total.nTracksPassNST_NOPA << "\n";
  std::cout << "[CUTFLOW] tracks passing NST>0 && NOPA==0 && TSDA==0: "
            << total.nTracksPassNST_NOPA_TSDA << "\n";

  std::cout << "[DONE] " << job.outFile << " rows=" << total.nTracksPassNST_NOPA_TSDA << "\n";
}

int main(int argc, char* argv[]) {
  unsigned int nThreads = 4U; // default

  const char* environment = std::getenv("MU2E_IMT_THREADS");
  if (environment != nullptr) {
    const int requested = std::atoi(environment);
    nThreads = requested > 0 ? static_cast<unsigned int>(requested) : 0U;
  }

  if (nThreads > 0U) {
    ROOT::EnableImplicitMT(nThreads);
    std::cout << "[INFO] EnableImplicitMT(" << nThreads << ")\n";
  } else {
    ROOT::DisableImplicitMT();
    std::cout << "[INFO] ImplicitMT disabled\n";
  }

  if (argc < 4) {
    std::cerr << "Usage: " << argv[0] << " <config.json> <input_spec> <output.root>\n";
    return 1;
  }

  const std::string configPath = argv[1];
  const std::string inputSpec = argv[2];
  const std::string outputPath = argv[3];

  const OutputConfig config = read_config(configPath);
  validate_variables(config.outputVariables);

  const Job job{
      inputSpec,
      config.inTree,
      outputPath,
      config.outTree,
      config.selection,
      config.trackType};

  std::cout << "[INFO] selection = " << config.selection << "\n";
  std::cout << "[INFO] trackType = " << config.trackType << "\n";
  std::cout << "[INFO] inputSpec = " << inputSpec << "\n";
  std::cout << "[INFO] output = " << outputPath << "\n";

  run_one(job, config.outputVariables);

  std::cout << "[ALL DONE]\n";
  return 0;
}