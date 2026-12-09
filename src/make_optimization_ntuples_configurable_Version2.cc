#include <ROOT/RDataFrame.hxx>
#include <ROOT/RDFHelpers.hxx>

#include <TChain.h>
#include <TFile.h>
#include <TTree.h>
#include <TSystem.h>

#include <nlohmann/json.hpp>

#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <numeric>

#include "EventWide2025.hh"

using json = nlohmann::json;
using namespace mu2e;

// -----------------------------------------------------------------------------
// Timing helper
// -----------------------------------------------------------------------------
class StageTimer {
 public:
  StageTimer() : start_(Clock::now()), last_(start_) {}

  void mark(const std::string& stage) {
    const auto now = Clock::now();
    const double dt = std::chrono::duration<double>(now - last_).count();
    const double total = std::chrono::duration<double>(now - start_).count();
    std::cout << std::fixed << std::setprecision(2)
              << "[TIMER] " << std::left << std::setw(28) << stage
              << " stage=" << std::setw(9) << dt << " s"
              << "  total=" << total << " s\n";
    last_ = now;
  }

 private:
  using Clock = std::chrono::steady_clock;
  Clock::time_point start_;
  Clock::time_point last_;
};

// -----------------------------------------------------------------------------
// Output variable enum
// -----------------------------------------------------------------------------
enum class Var : int {
  trkfit_mom_R = 0,
  trkquality,
  trkpid_score,
  t0err,
  lh_tandip,
  trkfit_time,
  min_dT,
  vetoed_count,
  absolute_min_dT,
  lh_d0,
  nhits,
  NST,
  st_boundary,
  NOPA,
  TSDA,
  nactive,
  pdg_parent,
  mc_trkfit_mom_R,
  mc_truth_valid,
  kCount
};

constexpr std::size_t kNumVars = static_cast<std::size_t>(Var::kCount);

static const std::unordered_map<std::string, Var>& var_lookup() {
  static const std::unordered_map<std::string, Var> table = {
      {"trkfit_mom_R", Var::trkfit_mom_R},
      {"trkquality", Var::trkquality},
      {"trkpid_score", Var::trkpid_score},
      {"t0err", Var::t0err},
      {"lh_tandip", Var::lh_tandip},
      {"trkfit_time", Var::trkfit_time},
      {"min_dT", Var::min_dT},
      {"absolute_min_dT", Var::absolute_min_dT},
      {"lh_d0", Var::lh_d0},
      {"nhits", Var::nhits},
      {"NST", Var::NST},
      {"st_boundary", Var::st_boundary},
      {"NOPA", Var::NOPA},
      {"TSDA", Var::TSDA},
      {"nactive", Var::nactive},
      {"mc_trkfit_mom_R", Var::mc_trkfit_mom_R},
      {"mc_truth_valid", Var::mc_truth_valid},
      {"pdg_parent", Var::pdg_parent}};
  return table;
}

using VarMask = std::array<bool, kNumVars>;

static inline bool has(const VarMask& mask, Var v) {
  return mask[static_cast<std::size_t>(v)];
}

// -----------------------------------------------------------------------------
// Data structures
// -----------------------------------------------------------------------------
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

struct OutputTuning {
  Long64_t autoFlush = -30000000;  // negative = bytes (ROOT convention), ~30 MB
  Int_t basketSize = 256000;       // bytes per branch basket
  int compression = 1;             // 1 = fast; 0 = none; 505 = ZSTD level 5
};

struct OutputRow {
  int run = 0;
  int subrun = 0;
  int event = 0;

  float trkfit_mom_R = 0.0f;
  float mc_trkfit_mom_R = 0.0f;
  float trkquality = 0.0f;
  float trkpid_score = 0.0f;
  float t0err = 0.0f;
  float lh_tandip = 0.0f;
  float trkfit_time = 0.0f;
  int mc_truth_valid = 0;
  float min_dT = -9999.0f;
  float absolute_min_dT = -9999.0f;
  float lh_d0 = 0.0f;

  int nhits = 0;
  int NST = 0;
  int st_boundary = 0;
  int NOPA = 0;
  int TSDA = 0;
  int nactive = 0;
  int vetoed_count = 0;
  int pdg_parent = 0;
};

struct CutflowCounter {
  ULong64_t nEvents = 0;
  ULong64_t nTracksTotal = 0;
  ULong64_t nTracksSelected = 0;
  ULong64_t nTracksWritten = 0;
  ULong64_t nTracksPassNST = 0;
  ULong64_t nTracksPassNST_NOPA = 0;
  ULong64_t nTracksPassNST_NOPA_TSDA = 0;

  void add(const CutflowCounter& o) {
    nEvents += o.nEvents;
    nTracksTotal += o.nTracksTotal;
    nTracksSelected += o.nTracksSelected;
    nTracksWritten += o.nTracksWritten;
    nTracksPassNST += o.nTracksPassNST;
    nTracksPassNST_NOPA += o.nTracksPassNST_NOPA;
    nTracksPassNST_NOPA_TSDA += o.nTracksPassNST_NOPA_TSDA;
  }
};

// -----------------------------------------------------------------------------
// Utilities
// -----------------------------------------------------------------------------
static inline std::string trim(const std::string& value) {
  const auto begin = value.find_first_not_of(" \t\r\n");
  if (begin == std::string::npos) return "";
  const auto end = value.find_last_not_of(" \t\r\n");
  return value.substr(begin, end - begin + 1);
}

static bool ends_with(const std::string& value, const std::string& suffix) {
  return value.size() >= suffix.size() &&
         value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0;
}

static long long env_ll(const char* name, long long fallback) {
  const char* v = std::getenv(name);
  if (v == nullptr || *v == '\0') return fallback;
  try {
    return std::stoll(v);
  } catch (...) {
    std::cerr << "[WARN] Could not parse " << name << "='" << v
              << "', using default " << fallback << "\n";
    return fallback;
  }
}

static void add_files_from_txt(TChain& chain, const std::string& textFile) {
  std::ifstream input(textFile);
  if (!input) throw std::runtime_error("Cannot open file list: " + textFile);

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

  if (nAdded == 0) throw std::runtime_error("No files were added from: " + textFile);
  std::cout << "[INFO] " << textFile << " -> " << nAdded << " files\n";
}

static void add_input_spec(TChain& chain, const std::string& inputSpec) {
  if (ends_with(inputSpec, ".txt")) {
    add_files_from_txt(chain, inputSpec);
    return;
  }

  const int added = chain.Add(inputSpec.c_str());
  if (added <= 0) throw std::runtime_error("No files matched: " + inputSpec);
  std::cout << "[INFO] input spec '" << inputSpec << "' -> " << added << " file(s)\n";
}

static OutputConfig read_config(const std::string& configPath) {
  std::ifstream input(configPath);
  if (!input) throw std::runtime_error("Cannot open config JSON: " + configPath);

  json document;
  input >> document;

  OutputConfig config;
  config.selection = document.at("selection").get<std::string>();
  config.outputVariables =
      document.at("output_variables").get<std::vector<std::string>>();

  if (document.contains("in_tree"))
    config.inTree = document.at("in_tree").get<std::string>();
  if (document.contains("out_tree"))
    config.outTree = document.at("out_tree").get<std::string>();
  if (document.contains("track_type"))
    config.trackType = document.at("track_type").get<std::string>();

  return config;
}

// Converts names to enums once: validates, deduplicates, preserves order.
static std::vector<Var> parse_variables(const std::vector<std::string>& names,
                                        VarMask& mask) {
  mask.fill(false);
  std::vector<Var> ordered;
  ordered.reserve(names.size());

  const auto& lookup = var_lookup();
  for (const auto& name : names) {
    const auto it = lookup.find(name);
    if (it == lookup.end())
      throw std::runtime_error("Unknown output variable: " + name);

    const auto idx = static_cast<std::size_t>(it->second);
    if (mask[idx]) {
      std::cerr << "[WARN] duplicate output variable dropped: " << name << "\n";
      continue;
    }
    mask[idx] = true;
    ordered.push_back(it->second);
  }
  return ordered;
}

// -----------------------------------------------------------------------------
// Row construction: only requested fields are computed.
// NST / NOPA / TSDA are passed in (already computed by preselection).
// -----------------------------------------------------------------------------
static inline void make_output_row(OutputRow& row,
                                   const VarMask& mask,
                                   int run, int subrun, int event,
                                   const mu2e::TrackEvent& track,
                                   const std::vector<mu2e::CrvHitInfoReco>& crvHits,
                                   int NST, int NOPA, int TSDA) {
  row.run = run;
  row.subrun = subrun;
  row.event = event;

  row.NST = NST;
  row.NOPA = NOPA;
  row.TSDA = TSDA;

  const float trkTime = track.get_trkfit_time();
  row.trkfit_time = trkTime;

  const float truthMomentum = track.get_mc_mom_entrance();

  row.mc_trkfit_mom_R = truthMomentum;
  row.mc_truth_valid =
    std::isfinite(truthMomentum) && truthMomentum > 0.0f;
  
  if (has(mask, Var::trkfit_mom_R)) row.trkfit_mom_R = track.get_trkfit_mom().R();
  if (has(mask, Var::trkquality))   row.trkquality = track.get_trkqual();
  if (has(mask, Var::trkpid_score)) row.trkpid_score = track.get_trkpid_score();
  if (has(mask, Var::t0err))        row.t0err = track.get_t0err();
  if (has(mask, Var::lh_tandip))    row.lh_tandip = track.get_loophelix_tanDip();
  if (has(mask, Var::lh_d0))        row.lh_d0 = track.get_loophelix_d0();
  if (has(mask, Var::nhits))        row.nhits = track.get_nhits0();
  if (has(mask, Var::st_boundary))  row.st_boundary = track.get_st_boundary() ? 1 : 0;
  if (has(mask, Var::nactive))      row.nactive = track.get_nactive0();
  if (has(mask, Var::pdg_parent))   row.pdg_parent = track.get_sim_pdg_parent();

  const bool needDT = has(mask, Var::min_dT) || has(mask, Var::absolute_min_dT);
  if (needDT && !crvHits.empty()) {
    mu2e::TrackEvent mutableTrack = track;  // set_crv_min_dT needs non-const ref
    const float deltaT = set_crv_min_dT(mutableTrack, crvHits, trkTime);
    row.min_dT = deltaT;
    row.absolute_min_dT = std::abs(deltaT);
  }
}

// -----------------------------------------------------------------------------
// Branch creation via enum switch
// -----------------------------------------------------------------------------
static void create_requested_branches(TTree& tree,
                                      const std::vector<Var>& vars,
                                      OutputRow& row) {
  tree.Branch("run", &row.run, "run/I");
  tree.Branch("subrun", &row.subrun, "subrun/I");
  tree.Branch("event", &row.event, "event/I");

  for (const Var v : vars) {
    switch (v) {
    case Var::trkfit_mom_R:    tree.Branch("trkfit_mom_R", &row.trkfit_mom_R, "trkfit_mom_R/F"); break;
    case Var::mc_trkfit_mom_R: tree.Branch("mc_trkfit_mom_R", &row.mc_trkfit_mom_R, "mc_trkfit_mom_R/F"); break;
    case Var::trkquality:      tree.Branch("trkquality", &row.trkquality, "trkquality/F"); break;
    case Var::trkpid_score:    tree.Branch("trkpid_score", &row.trkpid_score, "trkpid_score/F"); break;
    case Var::t0err:           tree.Branch("t0err", &row.t0err, "t0err/F"); break;
    case Var::lh_tandip:       tree.Branch("lh_tandip", &row.lh_tandip, "lh_tandip/F"); break;
    case Var::trkfit_time:     tree.Branch("trkfit_time", &row.trkfit_time, "trkfit_time/F"); break;

    case Var::mc_truth_valid:
    tree.Branch(
        "mc_truth_valid",
        &row.mc_truth_valid,
        "mc_truth_valid/I");
    break;
    
    case Var::min_dT:          tree.Branch("min_dT", &row.min_dT, "min_dT/F"); break;
    case Var::absolute_min_dT: tree.Branch("absolute_min_dT", &row.absolute_min_dT, "absolute_min_dT/F"); break;
    case Var::lh_d0:           tree.Branch("lh_d0", &row.lh_d0, "lh_d0/F"); break;
    case Var::nhits:           tree.Branch("nhits", &row.nhits, "nhits/I"); break;
    case Var::NST:             tree.Branch("NST", &row.NST, "NST/I"); break;
    case Var::st_boundary:     tree.Branch("st_boundary", &row.st_boundary, "st_boundary/I"); break;
    case Var::NOPA:            tree.Branch("NOPA", &row.NOPA, "NOPA/I"); break;
    case Var::TSDA:            tree.Branch("TSDA", &row.TSDA, "TSDA/I"); break;
    case Var::nactive:         tree.Branch("nactive", &row.nactive, "nactive/I"); break;
    case Var::pdg_parent:      tree.Branch("pdg_parent", &row.pdg_parent, "pdg_parent/I"); break;
    case Var::kCount:          break;
    }
  }
}

// -----------------------------------------------------------------------------
// Main processing
// -----------------------------------------------------------------------------
static void run_one(const Job& job,
                    const std::vector<std::string>& requestedVariables,
                    const OutputTuning& tuning,
                    StageTimer& timer) {
  VarMask mask;
  const std::vector<Var> vars = parse_variables(requestedVariables, mask);

  TChain chain(job.inTree.c_str());
  add_input_spec(chain, job.inputSpec);
  const Long64_t nEntries = chain.GetEntries();
  std::cout << "[INFO] input entries = " << nEntries << "\n";
  timer.mark("open input chain");

  ROOT::RDataFrame dataframe(chain);
  auto rootNode = std::make_shared<ROOT::RDF::RNode>(dataframe);

  EventWide2025 eventWide(rootNode, job.trackType, job.selection, true);

      auto c_df_event               = eventWide.df_event->Count();
  auto c_goodfit_status         = eventWide.df_pass_goodfit_status->Count();
  auto c_pass_entrance          = eventWide.df_pass_entrance->Count();
  auto c_is_electron            = eventWide.df_is_electron->Count();
  auto c_pass_downstream        = eventWide.df_pass_downstream->Count();
  auto c_pass_charge            = eventWide.df_pass_charge->Count();
  auto c_pass_trigger_bits      = eventWide.df_pass_trigger_bits->Count();
  auto c_pass_upstream_veto     = eventWide.df_pass_upstream_veto->Count();
  auto c_pass_multitrk_veto     = eventWide.df_pass_multitrk_veto->Count();


  std::cout << "\n[EVENTWIDE COUNTS]\n";
  std::cout << "  df_event (passConstruction):          " << *c_df_event << "\n";
  std::cout << "  pass_goodfit_and_status:              " << *c_goodfit_status << "\n";
  std::cout << "  pass_entrance:                        " << *c_pass_entrance << "\n";
  std::cout << "  pass_is_electron:                     " << *c_is_electron << "\n";
  std::cout << "  pass_is_downstream:                   " << *c_pass_downstream << "\n";
  std::cout << "  pass_charge:                          " << *c_pass_charge << "\n";
  std::cout << "  pass_trigger_bits:                    " << *c_pass_trigger_bits << "\n";
  std::cout << "  pass_upstream_veto:                   " << *c_pass_upstream_veto << "\n";
  std::cout << "  pass_multitrk_veto:                   " << *c_pass_multitrk_veto << "\n";

  ROOT::RDF::RNode node = *eventWide.df_pass_multitrk_veto;
  timer.mark("build RDF graph (lazy)");

  const unsigned int nSlots =
      ROOT::IsImplicitMTEnabled() ? ROOT::GetThreadPoolSize() : 1U;

  std::vector<std::vector<OutputRow>> rowsBySlot(nSlots);
  std::vector<CutflowCounter> cutflowBySlot(nSlots);

  const double rowsPerEventGuess = 0.6;
  const std::size_t totalRowsGuess =
      static_cast<std::size_t>(static_cast<double>(nEntries) * rowsPerEventGuess);
  for (auto& rows : rowsBySlot) rows.reserve(totalRowsGuess / nSlots + 2048);

  // The event loop runs here (all upstream Defines/Filters execute now).
  node.ForeachSlot(
      [&](unsigned int slot,
          const int run,
          const int subrun,
          const int event,
          const std::vector<mu2e::TrackEvent>& allTracks,
          const mu2e::TrackEventIndices& selectedIndices,
          const std::vector<mu2e::CrvHitInfoReco>& crvHits) {
        auto& rows = rowsBySlot[slot];
        auto& cutflow = cutflowBySlot[slot];

        cutflow.nEvents += 1;
        cutflow.nTracksTotal += allTracks.size();
        cutflow.nTracksSelected += selectedIndices.size();

        const std::size_t nAll = allTracks.size();

        for (const auto trackIndex : selectedIndices) {
          if (trackIndex >= nAll) continue;
          const auto& track = allTracks[trackIndex];

	  // Compute once; do NOT hard-cut these here.
          const int NST = track.get_trk_nstup() + track.get_trk_nstdown();
          //if (NST <= 0) continue;
          //cutflow.nTracksPassNST += 1;

          const int NOPA = track.get_trk_opainter();
          //if (NOPA != 0) continue;
          //cutflow.nTracksPassNST_NOPA += 1;

          const int TSDA = track.get_trk_tsdainter();
          //if (TSDA != 0) continue;
          //cutflow.nTracksPassNST_NOPA_TSDA += 1;

	  // Diagnostic counters only (no rejection).
          if (NST > 0) {
            ++cutflow.nTracksPassNST;
            if (NOPA == 0) {
              ++cutflow.nTracksPassNST_NOPA;
              if (TSDA == 0) {
                ++cutflow.nTracksPassNST_NOPA_TSDA;
              }
            }
          }

          rows.emplace_back();
          make_output_row(rows.back(), mask, run, subrun, event,
                          track, crvHits, NST, NOPA, TSDA);

	  ++cutflow.nTracksWritten;
	  
	}
      },
      {"run", "subrun", "event",
       "tracksEvent", "tracksEvent_pass_multitrk_veto", "crvcoincs"});

  timer.mark("event loop");

  // ---- Output ---------------------------------------------------------------
  TFile outputFile(job.outFile.c_str(), "RECREATE", "", tuning.compression);
  if (outputFile.IsZombie())
    throw std::runtime_error("Cannot create output file: " + job.outFile);

  TTree outputTree(job.outTree.c_str(), job.outTree.c_str());
  OutputRow outputRow;
  create_requested_branches(outputTree, vars, outputRow);

  outputTree.SetAutoFlush(tuning.autoFlush);
  if (tuning.basketSize > 0) outputTree.SetBasketSize("*", tuning.basketSize);

  CutflowCounter total;
  for (std::size_t slot = 0; slot < rowsBySlot.size(); ++slot) {
    for (const auto& row : rowsBySlot[slot]) {
      outputRow = row;
      outputTree.Fill();
    }
    total.add(cutflowBySlot[slot]);

    // Free slot memory as soon as it's written.
    std::vector<OutputRow>().swap(rowsBySlot[slot]);
  }

  outputFile.cd();
  outputTree.Write();
  outputFile.Close();
  timer.mark("write output");

  // ---- Report ---------------------------------------------------------------
  std::cout << "[CUTFLOW] events seen: " << total.nEvents << "\n";
  std::cout << "[CUTFLOW] tracks in canonical tracksEvent: " << total.nTracksTotal << "\n";
  std::cout << "[CUTFLOW] tracks selected by multitrack veto: " << total.nTracksSelected << "\n";
  std::cout << "[CUTFLOW] tracks written (no NST/NOPA/TSDA/st_boundary hard cuts): "
            << total.nTracksWritten << "\n";
  std::cout << "[CUTFLOW] tracks passing NST>0: " << total.nTracksPassNST << "\n";
  std::cout << "[CUTFLOW] tracks passing NST>0 && NOPA==0: " << total.nTracksPassNST_NOPA << "\n";
  std::cout << "[CUTFLOW] tracks passing NST>0 && NOPA==0 && TSDA==0: "
            << total.nTracksPassNST_NOPA_TSDA << "\n";
  std::cout << "[DONE] " << job.outFile << " rows=" << total.nTracksWritten << "\n";
}

// -----------------------------------------------------------------------------
// main
// -----------------------------------------------------------------------------
int main(int argc, char* argv[]) {
  if (gSystem->Load("libeventntuple_dict") < 0 ||
      gSystem->Load("libsingleelectron_dict") < 0) {
    std::cerr << "Error: could not load EventNtuple or singleElectron ROOT dictionaries.\n";
    return 1;
  }
  StageTimer timer;

  // Threads: default 4, override with MU2E_IMT_THREADS (0 disables).
  const long long requestedThreads = env_ll("MU2E_IMT_THREADS", 4);
  if (requestedThreads > 0) {
    ROOT::EnableImplicitMT(static_cast<unsigned int>(requestedThreads));
    std::cout << "[INFO] EnableImplicitMT(" << requestedThreads << ")\n";
  } else {
    ROOT::DisableImplicitMT();
    std::cout << "[INFO] ImplicitMT disabled\n";
  }

  // Output tuning hooks.
  OutputTuning tuning;
  tuning.autoFlush = env_ll("MU2E_AUTOFLUSH", tuning.autoFlush);
  tuning.basketSize = static_cast<Int_t>(env_ll("MU2E_BASKET_SIZE", tuning.basketSize));
  tuning.compression = static_cast<int>(env_ll("MU2E_COMPRESSION", tuning.compression));

  std::cout << "[INFO] AutoFlush=" << tuning.autoFlush
            << " BasketSize=" << tuning.basketSize
            << " Compression=" << tuning.compression << "\n";

  if (argc < 4) {
    std::cerr << "Usage: " << argv[0] << " <config.json> <input_spec> <output.root>\n"
              << "Env: MU2E_IMT_THREADS, MU2E_AUTOFLUSH, MU2E_BASKET_SIZE, MU2E_COMPRESSION\n";
    return 1;
  }

  const std::string configPath = argv[1];
  const std::string inputSpec = argv[2];
  const std::string outputPath = argv[3];

  const OutputConfig config = read_config(configPath);

  const Job job{inputSpec, config.inTree, outputPath,
                config.outTree, config.selection, config.trackType};

  std::cout << "[INFO] selection = " << config.selection << "\n";
  std::cout << "[INFO] trackType = " << config.trackType << "\n";
  std::cout << "[INFO] inputSpec = " << inputSpec << "\n";
  std::cout << "[INFO] output = " << outputPath << "\n";
  timer.mark("setup/config");

  try {
    run_one(job, config.outputVariables, tuning, timer);
  } catch (const std::exception& e) {
    std::cerr << "[ERROR] " << e.what() << "\n";
    return 2;
  }

  timer.mark("finished");
  std::cout << "[ALL DONE]\n";
  return 0;
}
