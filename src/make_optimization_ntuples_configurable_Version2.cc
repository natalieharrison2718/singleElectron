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
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>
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

static inline std::string trim(const std::string& s) {
  const auto begin = s.find_first_not_of(" \t\r\n");

  if (begin == std::string::npos) {
    return "";
  }

  const auto end = s.find_last_not_of(" \t\r\n");
  return s.substr(begin, end - begin + 1);
}

static bool ends_with(
    const std::string& value,
    const std::string& suffix)
{
  return value.size() >= suffix.size() &&
         value.compare(
             value.size() - suffix.size(),
             suffix.size(),
             suffix) == 0;
}

static void add_files_from_txt(
    TChain& chain,
    const std::string& textFile)
{
  std::ifstream input(textFile);

  if (!input) {
    throw std::runtime_error(
        "Cannot open text file list: " + textFile);
  }

  std::string line;
  std::size_t nAdded = 0;

  while (std::getline(input, line)) {
    line = trim(line);

    if (line.empty() || line.front() == '#') {
      continue;
    }

    const int added = chain.Add(line.c_str());

    if (added > 0) {
      nAdded += static_cast<std::size_t>(added);
    } else {
      std::cerr
          << "[WARN] No files matched line: "
          << line
          << "\n";
    }
  }

  if (nAdded == 0) {
    throw std::runtime_error(
        "No ROOT files were added from: " + textFile);
  }

  std::cout
      << "[INFO] "
      << textFile
      << " -> "
      << nAdded
      << " file(s)\n";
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
    throw std::runtime_error(
        "No files matched or were added from input specification: " +
        inputSpec);
  }

  std::cout
      << "[INFO] input spec '"
      << inputSpec
      << "' -> "
      << added
      << " file(s)\n";
}

struct OutputConfig {
  std::string selection;
  std::vector<std::string> outputVariables;

  std::string inTree = "EventNtuple/ntuple";
  std::string outTree = "outTree";
  std::string trackType = "electron";
};

static OutputConfig read_config(
    const std::string& configPath)
{
  std::ifstream input(configPath);

  if (!input) {
    throw std::runtime_error(
        "Cannot open configuration JSON: " + configPath);
  }

  json document;
  input >> document;

  OutputConfig config;

  config.selection =
      document.at("selection").get<std::string>();

  config.outputVariables =
      document.at("output_variables")
          .get<std::vector<std::string>>();

  if (document.contains("in_tree")) {
    config.inTree =
        document.at("in_tree").get<std::string>();
  }

  if (document.contains("out_tree")) {
    config.outTree =
        document.at("out_tree").get<std::string>();
  }

  if (document.contains("track_type")) {
    config.trackType =
        document.at("track_type").get<std::string>();
  }

  return config;
}

static void validate_variables(
    const std::vector<std::string>& variables)
{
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
      throw std::runtime_error(
          "Unknown output variable requested: " + variable);
    }
  }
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
      std::cerr
          << "[WARN] Duplicate output variable dropped: "
          << variable
          << "\n";
    }
  }

  return output;
}

static int get_pdg_parent_safe(
    const mu2e::TrackEvent& track)
{
  return track.get_sim_pdg_parent();
}

static int get_nactive_safe(
    const mu2e::TrackEvent&,
    const std::vector<mu2e::CrvHitInfoReco>& crvHits)
{
  /*
   * This preserves the behavior of the original script.
   * It returns the number of reconstructed CRV coincidences
   * associated with the event.
   */
  return static_cast<int>(crvHits.size());
}

struct CutflowCounter {
  ULong64_t nEvents = 0;
  ULong64_t nTracksTotal = 0;
  ULong64_t nTracksSelected = 0;
  ULong64_t nTracksPassNST_NOPA = 0;
};

static void run_one(
    const Job& job,
    const std::vector<std::string>& requestedVariables)
{
  const auto variables =
      deduplicate_keep_order(requestedVariables);

  std::cout
      << "\n[INFO] Running input: "
      << job.inputSpec
      << "\n";

  TChain chain(job.inTree.c_str());
  add_input_spec(chain, job.inputSpec);

  ROOT::RDataFrame dataframe(chain);

  auto rootNode =
      std::make_shared<ROOT::RDF::RNode>(dataframe);

  EventWide2025 eventWide(
      rootNode,
      job.trackType,
      job.selection);

  /*
   * IMPORTANT:
   *
   * tracksEvent_pass_multitrk_veto is not a
   * std::vector<TrackEvent>.
   *
   * EventWide2025 carries indices through the cut stages:
   *
   *   using TrackEventIndices = std::vector<std::size_t>;
   *
   * Therefore this node contains:
   *
   *   - tracksEvent:
   *       std::vector<mu2e::TrackEvent>
   *
   *   - tracksEvent_pass_multitrk_veto:
   *       mu2e::TrackEventIndices
   */
  ROOT::RDF::RNode node =
      *eventWide.df_pass_multitrk_veto;

  TFile outputFile(
      job.outFile.c_str(),
      "RECREATE");

  if (outputFile.IsZombie()) {
    throw std::runtime_error(
        "Cannot create output ROOT file: " +
        job.outFile);
  }

  TTree outputTree(
      job.outTree.c_str(),
      job.outTree.c_str());

  int run = 0;
  int subrun = 0;
  int event = 0;

  outputTree.Branch(
      "run",
      &run,
      "run/I");

  outputTree.Branch(
      "subrun",
      &subrun,
      "subrun/I");

  outputTree.Branch(
      "event",
      &event,
      "event/I");

  std::unordered_map<std::string, float> floatBuffers;
  std::unordered_map<std::string, int> intBuffers;

  for (const auto& variable : variables) {
    const bool isIntegerVariable =
        variable == "nhits" ||
        variable == "NST" ||
        variable == "NOPA" ||
        variable == "TSDA" ||
        variable == "nactive" ||
        variable == "pdg_parent";

    if (isIntegerVariable) {
      intBuffers[variable] = 0;

      outputTree.Branch(
          variable.c_str(),
          &intBuffers[variable],
          (variable + "/I").c_str());
    } else {
      floatBuffers[variable] = 0.0f;

      outputTree.Branch(
          variable.c_str(),
          &floatBuffers[variable],
          (variable + "/F").c_str());
    }
  }

  std::mutex fillMutex;
  CutflowCounter cutflow;

  node.Foreach(
      [&](const int eventRun,
          const int eventSubrun,
          const int eventNumber,
          const std::vector<mu2e::TrackEvent>& allTracks,
          const mu2e::TrackEventIndices& selectedIndices,
          const std::vector<mu2e::CrvHitInfoReco>& crvHits) {
        std::lock_guard<std::mutex> lock(fillMutex);

        cutflow.nEvents += 1;
        cutflow.nTracksTotal +=
            static_cast<ULong64_t>(allTracks.size());
        cutflow.nTracksSelected +=
            static_cast<ULong64_t>(selectedIndices.size());

        /*
         * selectedIndices contains indices into allTracks.
         */
        for (const std::size_t trackIndex : selectedIndices) {
          if (trackIndex >= allTracks.size()) {
            std::cerr
                << "[WARN] Selected track index "
                << trackIndex
                << " is outside allTracks size "
                << allTracks.size()
                << "\n";

            continue;
          }

          /*
           * Make a local copy because the CRV helper takes a
           * non-const TrackEvent& and stores min_dT in the object.
           */
          mu2e::TrackEvent track =
              allTracks[trackIndex];

          const int NST =
              track.get_trk_nstup() +
              track.get_trk_nstdown();

          const int NOPA =
              track.get_trk_opainter();

          /*
           * These checks preserve the original behavior of the
           * optimization ntuple producer.
           */
          if (!(NST > 0)) {
            continue;
          }

          if (!(NOPA == 0)) {
            continue;
          }

          const float minDT =
              crvHits.empty()
                  ? -9999.0f
                  : set_crv_min_dT(
                        track,
                        crvHits,
                        track.get_trkfit_time());

          const float absoluteMinDT =
              std::abs(minDT);

          const int nactive =
              get_nactive_safe(track, crvHits);

          const int pdgParent =
              get_pdg_parent_safe(track);

          run = eventRun;
          subrun = eventSubrun;
          event = eventNumber;

          for (const auto& variable : variables) {
            if (variable == "trkfit_mom_R") {
              floatBuffers[variable] =
                  track.get_trkfit_mom().R();
            } else if (variable == "trkquality") {
              floatBuffers[variable] =
                  track.get_trkqual();
            } else if (variable == "trkpid_score") {
              floatBuffers[variable] =
                  track.get_trkpid_score();
            } else if (variable == "t0err") {
              floatBuffers[variable] =
                  track.get_lh_t0err();
            } else if (variable == "lh_tandip") {
              floatBuffers[variable] =
                  track.get_loophelix_tanDip();
            } else if (variable == "trkfit_time") {
              floatBuffers[variable] =
                  track.get_trkfit_time();
            } else if (variable == "min_dT") {
              floatBuffers[variable] =
                  minDT;
            } else if (variable == "absolute_min_dT") {
              floatBuffers[variable] =
                  absoluteMinDT;
            } else if (variable == "lh_d0") {
              floatBuffers[variable] =
                  track.get_loophelix_d0();
            } else if (variable == "nhits") {
              intBuffers[variable] =
                  track.get_nhits0();
            } else if (variable == "NST") {
              intBuffers[variable] =
                  NST;
            } else if (variable == "NOPA") {
              intBuffers[variable] =
                  NOPA;
            } else if (variable == "TSDA") {
              intBuffers[variable] =
                  track.get_trk_tsdainter();
            } else if (variable == "nactive") {
              intBuffers[variable] =
                  nactive;
            } else if (variable == "pdg_parent") {
              intBuffers[variable] =
                  pdgParent;
            }
          }

          outputTree.Fill();
          cutflow.nTracksPassNST_NOPA += 1;
        }
      },
      {
          "run",
          "subrun",
          "event",
          "tracksEvent",
          "tracksEvent_pass_multitrk_veto",
          "crvcoincs"});

  outputFile.cd();
  outputTree.Write();
  outputFile.Close();

  std::cout
      << "[CUTFLOW] events seen: "
      << cutflow.nEvents
      << "\n";

  std::cout
      << "[CUTFLOW] tracks in canonical tracksEvent: "
      << cutflow.nTracksTotal
      << "\n";

  std::cout
      << "[CUTFLOW] tracks selected by multitrack veto: "
      << cutflow.nTracksSelected
      << "\n";

  std::cout
      << "[CUTFLOW] tracks passing NST>0 && NOPA==0: "
      << cutflow.nTracksPassNST_NOPA
      << "\n";

  std::cout
      << "[DONE] "
      << job.outFile
      << " rows="
      << cutflow.nTracksPassNST_NOPA
      << "\n";
}

int main(
    int argc,
    char* argv[])
{
  /*
   * Memory-first default:
   * disable ROOT implicit multithreading unless explicitly enabled.
   *
   * Example:
   *
   *   export MU2E_IMT_THREADS=4
   */
  const char* threadEnvironment =
      std::getenv("MU2E_IMT_THREADS");

  if (threadEnvironment != nullptr) {
    const int requestedThreads =
        std::max(
            0,
            std::atoi(threadEnvironment));

    if (requestedThreads > 0) {
      ROOT::EnableImplicitMT(
          static_cast<unsigned>(requestedThreads));

      std::cout
          << "[INFO] EnableImplicitMT("
          << requestedThreads
          << ")\n";
    } else {
      ROOT::DisableImplicitMT();

      std::cout
          << "[INFO] ImplicitMT disabled "
             "(MU2E_IMT_THREADS<=0)\n";
    }
  } else {
    ROOT::DisableImplicitMT();

    std::cout
        << "[INFO] ImplicitMT disabled by default "
           "(set MU2E_IMT_THREADS to enable)\n";
  }

  if (argc < 4) {
    std::cerr
        << "Usage: "
        << argv[0]
        << " <config.json> <input_spec> <output.root>\n"
        << "\n"
        << "input_spec can be:\n"
        << "  - a single ROOT file\n"
        << "  - a wildcard pattern understood by TChain::Add\n"
        << "  - a .txt file containing one ROOT file per line\n";

    return 1;
  }

  const std::string configPath =
      argv[1];

  const std::string inputSpec =
      argv[2];

  const std::string outputFile =
      argv[3];

  const OutputConfig config =
      read_config(configPath);

  validate_variables(
      config.outputVariables);

  const Job job{
      inputSpec,
      config.inTree,
      outputFile,
      config.outTree,
      config.selection,
      config.trackType};

  std::cout
      << "[INFO] selection = "
      << config.selection
      << "\n";

  std::cout
      << "[INFO] trackType = "
      << config.trackType
      << "\n";

  std::cout
      << "[INFO] inTree = "
      << config.inTree
      << "\n";

  std::cout
      << "[INFO] outTree = "
      << config.outTree
      << "\n";

  std::cout
      << "[INFO] inputSpec = "
      << inputSpec
      << "\n";

  std::cout
      << "[INFO] output = "
      << outputFile
      << "\n";

  std::cout
      << "[INFO] output variables:\n";

  for (const auto& variable : config.outputVariables) {
    std::cout
        << "  - "
        << variable
        << "\n";
  }

  run_one(
      job,
      config.outputVariables);

  std::cout
      << "\n[ALL DONE]\n";

  return 0;
}