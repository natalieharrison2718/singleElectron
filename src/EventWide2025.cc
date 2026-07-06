/*
  EventWide2025.cc
  Author: Natalie Harrison
  Date: 2025-12-01

  Description:
    Implementation of the EventWide2025 class constructor which builds the RDataFrame
    transformation/filter pipeline used by truthPDGEventWide2025_all.

    Responsibilities:
      - Read selection "cuts" from JSON files located in ../cuts/<selection>.json.
        If the file is missing or keys are absent, default permissive values are used.
      - Define constants on the RDF node for cut parameters (nactive_cut, demfit_t0_min_cut, etc.).
      - Create TrackEvent objects per event (via makeTrackEvent called in an RDF Define).
      - Apply progressive filters and create multiple RDF nodes for stages of the selection:
        * df_event (make TrackEvents and require at least one)
        * df_pass_upstream (remove upstream tracks)
        * df_pass_trkpid (apply track PID selection)
        * df_var_defn (define scalar columns derived from TrackEvent for snapshotting/histos)
        * df_lh_maxr and additional df_Nmin1_* nodes for N-1 studies
        * df_pass_crv, df_pass_momR, df_pass_signal_momR (CRV and momentum-based filters)
      - Print cut values on construction to aid verification.

    Notes:
      - The constructor expects a shared_ptr<ROOT::RDF::RNode> as the starting node.
      - The default track type is "electron" -> requested_trkpid = 11.
      - crvTimeSelection default behavior is supported (example "dt150" => crvTimeCut=2).
      - The JSON reading is robust: uses json.value(key, default) and catches parse errors.

    Maintainership:
      - If you add/remove cut keys in the JSON files, update the defines below accordingly.
      - If new TrackEvent fields are needed as columns, add them to df_var_defn.
*/

#include <vector>
#include "EventWide2025.hh"
#include <algorithm>
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TTreeReaderArray.h"
#include "ROOT/RVec.hxx"
#include "TBranch.h"
#include <iostream>
#include <nlohmann/json.hpp>
#include <ctime>
#include <iomanip>
#include <fstream>
#include <unordered_map>
#include <unordered_set>
#include <functional>
#include <sstream>
#include <set>
#include <stdexcept>

using namespace mu2e;
using nlohmann::json;

EventWide2025::EventWide2025(std::shared_ptr<ROOT::RDF::RNode> rootdf,
			     std::string track_Type,
			     std::string selection)
{
  gErrorIgnoreLevel = kError;
  
  
  // initial RNode
  df_root = rootdf;
  
  // default cut values
  float nactive_cut = -1;
  float demfit_t0_min_cut = -999;
  float demfit_t0_max_cut = -999;
  float trkqual_cut = -999;
  float trkpid_cut = -1;
  float t0err_cut = 9999;
  float sig_mom_cut = -1;
  float ext_mom_cut = -1;
  float upstream_cut = -1;
  float NST_cut = -1;
  float NOPA_cut = -1;

  // cut name -> JSON spec for configurable variable/operator/value
  std::unordered_map<std::string, json> trk_cut_specs;

  auto fmt_num = [](double x) {
    std::ostringstream os; os << std::setprecision(16) << x; return os.str();
  };

  std::vector<std::string> trk_cut_order = {
    "trkqual",
    "trkpid",
    "nactive",
    "t0err",
    "NST",
        "NOPA",
        "t0"
  };
  
  
    
  // Build JSON filename and attempt to open
  std::string jsonName = "../cuts/" + selection + ".json";
  std::ifstream ifs(jsonName);
  if (!ifs) {
    std::cerr << "Warning: could not open cuts JSON file '" << jsonName << "'. Using default (permissive) cuts." << std::endl;
  } else {
    try {
      json j = json::parse(ifs);
      
      // Allow either top-level object with keys, or an entry keyed by the selection name.
      json config = j;
      if (j.contains(selection) && j[selection].is_object()) {
	config = j[selection];
      }
      
      // Read values with defaults (value(key, default))
      nactive_cut = config.value("cut_nactive", nactive_cut);
      demfit_t0_min_cut = config.value("cut_demfit_t0_min", demfit_t0_min_cut);
      demfit_t0_max_cut = config.value("cut_demfit_t0_max", demfit_t0_max_cut);
      t0err_cut = config.value("cut_t0err", t0err_cut);
      trkqual_cut = config.value("cut_trkqual", trkqual_cut);
      trkpid_cut = config.value("cut_trkpid", trkpid_cut);
      upstream_cut = config.value("cut_upstream", upstream_cut);
      NST_cut = config.value("cut_NST", NST_cut);
      NOPA_cut = config.value("cut_NOPA", NOPA_cut);

      // Optional: configurable cut definitions for df_pass_trk_cuts
      // "trk_cuts": { "trkqual": {"var":"trkquality","op":">","value_var":"trkqual_cut","label":"pass_trkqual"}, ... }
      if (config.contains("trk_cuts") && config["trk_cuts"].is_object()) {
        trk_cut_specs.clear();
        for (auto it = config["trk_cuts"].begin(); it != config["trk_cuts"].end(); ++it) {
          if (!it.value().is_object()) {
            throw std::runtime_error("trk_cuts['" + it.key() + "'] must be an object.");
          }
          trk_cut_specs[it.key()] = it.value();
        }
    


      // Optional: configurable order for df_pass_trk_cuts
      // Example in JSON:
	// "trk_cut_order": ["trkqual","trkpid","nactive","t0err","NST","NOPA","t0"]
      if (config.contains("trk_cut_order") && config["trk_cut_order"].is_array()) {
	trk_cut_order.clear();
	for (const auto& c : config["trk_cut_order"]) {
	  if (c.is_string()) trk_cut_order.push_back(c.get<std::string>());
	}
	
	if (trk_cut_order.empty()) {
	  throw std::runtime_error("trk_cut_order is present but empty.");
	  }
      }
      
    } catch (const std::exception& e) {
      std::cerr << "Error parsing cuts JSON '" << jsonName << "': " << e.what()
		<< ". Using default (permissive) cuts." << std::endl;
    }

  
  // Print chosen cuts (concise)
  std::cout << "Cuts loaded for selection '" << selection << "': "
	    << "nactive>=" << nactive_cut << ", t0_min=" << demfit_t0_min_cut
	    << ", t0_max=" << demfit_t0_max_cut << ", t0err<" << t0err_cut
	    << ", trkqual>=" << trkqual_cut << ", NST>" << NST_cut << ", NOPA==" << NOPA_cut << std::endl;
  
  
  // Determine track pid to request
  int track_pid = -1;
  if (track_Type == "muon") track_pid = 13;
  else if (track_Type == "electron") track_pid = 11;
  
  // Node for custom cuts: define cut constants on the RDF node
  df_cuts = std::make_shared<ROOT::RDF::RNode>((*df_root)
        .Define("nactive_cut", [nactive_cut] { return nactive_cut; })
					       .Define("demfit_t0_min_cut", [demfit_t0_min_cut] { return demfit_t0_min_cut; })
					       .Define("demfit_t0_max_cut", [demfit_t0_max_cut] { return demfit_t0_max_cut; })
					       .Define("t0err_cut", [t0err_cut] { return t0err_cut; })
					       .Define("trkqual_cut", [trkqual_cut] { return trkqual_cut; })
					       .Define("trkpid_cut", [trkpid_cut] { return trkpid_cut; })
					       .Define("sig_mom_cut", [sig_mom_cut] { return sig_mom_cut; })
					       .Define("ext_mom_cut", [ext_mom_cut] { return ext_mom_cut; })
					       .Define("upstream_cut", [upstream_cut] { return upstream_cut; })
					       .Define("NST_cut", [NST_cut] { return NST_cut; })
					       .Define("NOPA_cut", [NOPA_cut] { return NOPA_cut; })
					       .Define("requested_trkpid", [track_pid] { return track_pid; })
					       );
  
  

  df_pass_trigger_bits = std::make_shared<ROOT::RDF::RNode>((*df_cuts)
							    .Filter([](bool trig_cpr_TrkDe_80m70p, bool trig_apr_TrkDe_80m70p, bool trig_tpr_TrkDe_80m70p)-> bool { return trig_cpr_TrkDe_80m70p && trig_tpr_TrkDe_80m70p && trig_apr_TrkDe_80m70p; }, {"trig_cpr_TrkDe_80m70p","trig_apr_TrkDe_80m70p","trig_apr_TrkDe_80m70p"},{"pass trigger bits"}));
  
  // Build tracksEvent and subsequent filters/nodes (preserve original logic)
  df_event = std::make_shared<ROOT::RDF::RNode>((*df_pass_trigger_bits)
						.Define("w", []()->float { return 1.0f; }, {})
						.Define("event_number", []() { static int current_event = 0; return current_event++; })
						.Define("tracksEvent",
							[](const std::vector<std::vector<mu2e::SimInfo>>& trkmcsim,
							   const std::vector<std::vector<mu2e::SurfaceStepInfo>>& trksegsmc,
							   const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
							   const std::vector<std::vector<mu2e::LoopHelixInfo>>& loopHelixInfo,
							   const ROOT::VecOps::RVec<Int_t>& nhits,
							   const ROOT::VecOps::RVec<Int_t>& nactive,
							   const ROOT::VecOps::RVec<Float_t>& trkqual,
							   const ROOT::VecOps::RVec<Int_t>& trk_status,
							   int event_num,
							   int event_run,
							   int event_subrun,
							   const ROOT::VecOps::RVec<Int_t>& track_pdg,
							   int sectorNumber,
							   const ROOT::VecOps::RVec<Float_t>& track_fitcon,
							   const ROOT::VecOps::RVec<Int_t>& track_nmatactive,
							   const ROOT::VecOps::RVec<Int_t>& track_nnullambig,
							   const ROOT::VecOps::RVec<Float_t>& calo_edep,
							   const ROOT::VecOps::RVec<Float_t>& calo_dt,
							   const ROOT::VecOps::RVec<Int_t>& trkmc_nstup,
							   const ROOT::VecOps::RVec<Int_t>& trkmc_nstdown,
							   const ROOT::VecOps::RVec<Int_t>& trkmc_nipaup,
							   const ROOT::VecOps::RVec<Int_t>& trkmc_nipadown,
							   const ROOT::VecOps::RVec<Int_t>& trk_nstup,
							   const ROOT::VecOps::RVec<Int_t>& trk_nstdown,
							   const ROOT::VecOps::RVec<Int_t>& trk_nipaup,
							   const ROOT::VecOps::RVec<Int_t>& trk_nipadown,
							   const ROOT::VecOps::RVec<Bool_t>& trk_opainter,const ROOT::VecOps::RVec<Float_t>& plane_primary_x, const ROOT::VecOps::RVec<Float_t>& plane_primary_y, const ROOT::VecOps::RVec<Float_t>& plane_primary_z, const ROOT::VecOps::RVec<Float_t>& plane_pos_x, const ROOT::VecOps::RVec<Float_t>& plane_pos_y, const ROOT::VecOps::RVec<Float_t>& plane_pos_z
							   ) -> std::vector<mu2e::TrackEvent> {
							  
							  return makeTrackEvent(trkmcsim, trksegsmc, trkSegsInfo, loopHelixInfo,
										nhits, nactive, trkqual, trk_status,
										event_num, event_run, event_subrun, track_pdg,
										sectorNumber, track_fitcon, track_nmatactive,
										track_nnullambig, calo_edep, calo_dt,trkmc_nstup, trkmc_nstdown, trkmc_nipaup, trkmc_nipadown,trk_nstup, trk_nstdown, trk_nipaup, trk_nipadown, trk_opainter);
							},
							{"trkmcsim", "trksegsmc", "trksegs", "trksegpars_lh",
							 "trk.nhits", "trk.nactive", "trkqual.result", "trk.status",
							 "event", "run", "subrun", "trk.pdg", "crvsummarymc.sectorNumber",
							 "trk.fitcon", "trk.nmatactive", "trk.nnullambig",
							 "trkcalohit.edep", "trkcalohit.dt","trkmc.nstup","trkmc.nstdown","trkmc.nipaup","trkmc.nipadown","trk.nstup","trk.nstdown","trk.nipaup","trk.nipadown","trk.opainter","crvcoincsmcplane.primary.fCoordinates.fX","crvcoincsmcplane.primary.fCoordinates.fY","crvcoincsmcplane.primary.fCoordinates.fZ","crvcoincsmcplane.pos.fCoordinates.fX","crvcoincsmcplane.pos.fCoordinates.fY","crvcoincsmcplane.pos.fCoordinates.fZ"})
						.Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool { return tracksEvent.size() > 0; },
							{"tracksEvent"}, {"passEntrance_And_EMinusFit"})
						);
  
    /*
    // Print progress per many events
    df_event->Foreach([](int event_number) {
    if (event_number % 100000 == 0) std::cout << "Processing event: " << event_number << std::endl;
    }, {"event_number"});
    */
  

  uint64_t total_events = 0;
  try {
    std::cout << "B1" << std::endl;
    // df_root points to the initial RNode (wrapped RDataFrame)                                                                           
        total_events = df_root->Count().GetValue();
        if (total_events == 0) {
	  std::cerr << "Warning: total event count is 0; percentage progress will be disabled." << std::endl;
        }
  } catch (const std::exception& e) {
    std::cerr << "Warning: exception while counting total events: " << e.what()
	      << ". Percentage progress will be disabled." << std::endl;
    total_events = 0;
  } catch (...) {
    std::cerr << "Warning: unknown exception while counting total events. Percentage progress will be disabled." << std::endl;
    total_events = 0;
  }
  
    std::cout << "B2" << std::endl;
    
    std::atomic<int> eventCounter(0);
    int progressPercentage = 5; // Update every 5% of events.     
#pragma omp parallel for
    for (int i = 0; i < total_events; i++) {
      int current = ++eventCounter;
      if (current % (total_events / 100 * progressPercentage) == 0) {
        std::cout << "Processed " << (100 * current / total_events) << "% of events...\n";
      }
    }
    
    
    /*
      df_pass_trigger_bits = std::make_shared<ROOT::RDF::RNode>((*df_event)
      .Filter([](bool trig_cpr_TrkDe_80m70p, bool trig_apr_TrkDe_80m70p, bool trig_tpr_TrkDe_80m70p)-> bool { return trig_cpr_TrkDe_80m70p && trig_tpr_TrkDe_80m70p && trig_apr_TrkDe_80m70p; }, {"trig_cpr_TrkDe_80m70p","trig_apr_TrkDe_80m70p","trig_apr_TrkDe_80m70p"},{"pass trigger bits"}));
    */
    
      // progressive filters and definitions (preserve original RDF pipeline)
    df_pass_upstream = std::make_shared<ROOT::RDF::RNode>((*df_event)
							  .Define("tracksEvent_pass_upstream", [](const std::vector<mu2e::TrackEvent>& tracksEvent) -> std::vector<mu2e::TrackEvent> {
            return tracks_pass_upstream(tracksEvent);
        }, {"tracksEvent"})
        .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool { return tracksEvent.size() > 0; },
                {"tracksEvent_pass_upstream"}, {"pass_upstream"})
    );


    df_pass_trkpid = std::make_shared<ROOT::RDF::RNode>((*df_pass_upstream)
        .Define("tracksEvent_pass_trkpid", [](const std::vector<mu2e::TrackEvent>& tracksEvent, int requested_trkpid, float trkpid_cut) -> std::vector<mu2e::TrackEvent> {
            return tracks_pass_trkpid(tracksEvent, requested_trkpid, trkpid_cut);
        }, {"tracksEvent_pass_upstream", "requested_trkpid", "trkpid_cut"})
        .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool { return tracksEvent.size() == 1; },
                {"tracksEvent_pass_trkpid"}, {"pass_trkpid"})
    );

    df_var_defn = std::make_shared<ROOT::RDF::RNode>((*df_pass_trkpid)
        .Define("trackEvent0", [](const std::vector<mu2e::TrackEvent>& tracksEvent) -> mu2e::TrackEvent { return tracksEvent.at(0); }, {"tracksEvent_pass_trkpid"})
        .Define("trkfit_mom_R", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_trkfit_mom().R(); }, {"trackEvent0"})
        .Define("trkfit_momerr", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_trkfit_momerr(); }, {"trackEvent0"})
        .Define("trkfit_time", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_trkfit_time(); }, {"trackEvent0"})
        .Define("t0err", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_loophelix_t0err(); }, {"trackEvent0"})
        .Define("nactive", [](mu2e::TrackEvent trackEvent0) -> int { return trackEvent0.get_nactive0(); }, {"trackEvent0"})
        .Define("nhits", [](mu2e::TrackEvent trackEvent0) -> int { return trackEvent0.get_nhits0(); }, {"trackEvent0"})
        .Define("nnullambig", [](mu2e::TrackEvent trackEvent0) -> int { return trackEvent0.get_trk_nnullambig0(); }, {"trackEvent0"})
        .Define("nmatactive", [](mu2e::TrackEvent trackEvent0) -> int { return trackEvent0.get_trk_nmatactive0(); }, {"trackEvent0"})
        .Define("lh_maxr", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_loophelix_maxr(); }, {"trackEvent0"})
        .Define("lh_d0", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_loophelix_d0(); }, {"trackEvent0"})
        .Define("lh_tandip", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_loophelix_tanDip(); }, {"trackEvent0"})
        .Define("trkquality", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_trkqual(); }, {"trackEvent0"})
        .Define("fitcon", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_trk_fitcon(); }, {"trackEvent0"})
        .Define("trk_status", [](mu2e::TrackEvent trackEvent0) -> int { return trackEvent0.get_trk_status(); }, {"trackEvent0"})
        .Define("mc_p_entrance", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_mc_mom_entrance(); }, {"trackEvent0"})
        .Define("mc_p_exit", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_mc_mom_exit(); }, {"trackEvent0"})
        .Define("trk_p_entrance", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_trk_mom_entrance(); }, {"trackEvent0"})
        .Define("trk_p_center", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_trk_mom_center(); }, {"trackEvent0"})
        .Define("trk_p_exit", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_trk_mom_exit(); }, {"trackEvent0"})
        .Define("mc_p_difference", [](float mc_p_entrance, float mc_p_exit) -> float { return (mc_p_entrance - mc_p_exit); }, {"mc_p_entrance", "mc_p_exit"})
        .Define("momres", [](float mc_p_entrance, float trk_p_entrance) -> float { return mc_p_entrance - trk_p_entrance; }, {"mc_p_entrance", "trk_p_entrance"})
        .Define("calo_E", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_calo_E(); }, {"trackEvent0"})
        .Define("calo_dt", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_calo_dt(); }, {"trackEvent0"})
        .Define("pdg_parent", [](mu2e::TrackEvent trackEvent0) -> int { return trackEvent0.get_sim_pdg_parent(); }, {"trackEvent0"})
        .Define("pdg_parent_mom", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_sim_pdg_parent_mom(); }, {"trackEvent0"})
						     .Define("pdg_parent_x", [](mu2e::TrackEvent trackEvent0)-> float { return trackEvent0.get_sim_parent_x(); }, {"trackEvent0"})
						     .Define("pdg_parent_y", [](mu2e::TrackEvent trackEvent0)-> float { return trackEvent0.get_sim_parent_y(); }, {"trackEvent0"})
						     .Define("pdg_parent_z", [](mu2e::TrackEvent trackEvent0)-> float { return trackEvent0.get_sim_parent_z(); }, {"trackEvent0"})
        .Define("pdg_child", [](mu2e::TrackEvent trackEvent0) -> int { return trackEvent0.get_sim_pdg_child(); }, {"trackEvent0"})
        .Define("event_num", [](mu2e::TrackEvent trackEvent0) -> int { return trackEvent0.get_event_num(); }, {"trackEvent0"})
        .Define("event_subrun", [](mu2e::TrackEvent trackEvent0) -> int { return trackEvent0.get_event_subrun(); }, {"trackEvent0"})
        .Define("calo_E_over_tracker_p", [](float calo_E, float trkfit_mom_R) -> float {
            if (trkfit_mom_R <= 0.0f) return -1.0f;
            return calo_E / trkfit_mom_R;
        }, {"calo_E", "trkfit_mom_R"})
        .Define("frac_active_hits", [](int nactive, int nhits)->float { return nhits ? static_cast<float>(nactive) / nhits : -1.0f; }, {"nactive", "nhits"})
        .Define("frac_hits_LHR_ambig", [](int nnullambig, int nhits)->float { return nhits ? static_cast<float>(nnullambig) / nhits : -1.0f; }, {"nnullambig", "nhits"})
        .Define("frac_hits_nmatactive", [](int nmatactive, int nhits)->float { return nhits ? static_cast<float>(nmatactive) / nhits : -1.0f; }, {"nmatactive", "nhits"})
        .Define("crvcoincs_reco", [](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs)->std::vector<mu2e::CrvHitInfoReco> { return crvcoincs; }, {"crvcoincs"})
        .Define("crvcoincs_mc", [](const std::vector<mu2e::CrvHitInfoMC>& crvcoincsmc)->std::vector<mu2e::CrvHitInfoMC> { return crvcoincsmc; }, {"crvcoincsmc"})
						     .Define("trigger_crvcoinc",[](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)-> mu2e::CrvHitInfoReco {
						       mu2e::CrvHitInfoReco test = {};
						       if (crvcoincs.size() == 0)
							 return test;
						       else
							 return find_trigger_crvcoinc(crvcoincs,trkfit_time); }, {"crvcoincs","trkfit_time"})
						     .Define("min_dT",[](mu2e::TrackEvent trackEvent0, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)-> float {

                                                           if (crvcoincs.size() == 0)
                                                             return -9999;
                                                           else
                                                             return set_crv_min_dT(trackEvent0, crvcoincs, trkfit_time);
                                                     },{"trackEvent0","crvcoincs","trkfit_time"})
						     .Define("sector_number", [](int sector_number)->int { return sector_number; }, {"crvsummarymc.sectorNumber"})
        .Define("cosmic_mom", [](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_sim_pdg_parent_mom(); }, {"trackEvent0"})
						     .Define("NST", [](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trk_nstup() + trackEvent0.get_trk_nstdown(); }, {"trackEvent0"})
						     .Define("NST_up", [](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trk_nstup(); }, {"trackEvent0"})
						     .Define("NST_down", [](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trk_nstdown(); }, {"trackEvent0"})
						     .Define("NIPA", [](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trk_nipaup() + trackEvent0.get_trk_nipadown(); }, {"trackEvent0"})
						     .Define("NOPA", [](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trk_opainter(); }, {"trackEvent0"})
						     .Define("NST_mc", [](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trkmc_nstup() + trackEvent0.get_trkmc_nstdown(); }, {"trackEvent0"})
                                                     .Define("NST_up_mc", [](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trkmc_nstup(); }, {"trackEvent0"})
                                                     .Define("NST_down_mc", [](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trkmc_nstdown(); }, {"trackEvent0"})
						     .Define("NIPA_mc", [](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trkmc_nipaup() + trackEvent0.get_trkmc_nipadown(); }, {"trackEvent0"})
                                                     .Define("NOPA_mc", [](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trkmc_opainter(); }, {"trackEvent0"})
						     .Define("UpstreamMCZ",[](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_UpstreamMCZ(); },{"trackEvent0"})
                                                 .Define("UpstreamRecoZ",[](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_UpstreamRecoZ(); },{"trackEvent0"})
                                                 .Define("UpstreamTrackerOnlyMCZ",[](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_UpstreamTrackerOnlyMCZ(); },{"trackEvent0"})
                                                 .Define("UpstreamTrackerOnlyRecoZ",[](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_UpstreamTrackerOnlyRecoZ(); },{"trackEvent0"})
						     .Define("plane_pos_x",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_plane_pos_x();},{"trackEvent0"})
						     .Define("plane_pos_y",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_plane_pos_y();},{"trackEvent0"})
						     .Define("plane_pos_z",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_plane_pos_z();},{"trackEvent0"})
						     .Define("plane_primary_x",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_plane_primary_x();},{"trackEvent0"})
						     .Define("plane_primary_y",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_plane_primary_y();},{"trackEvent0"})
						     .Define("plane_primary_z",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_plane_primary_z();},{"trackEvent0"})
						     .Define("vetoed_coincs_sector",[](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)->std::vector<mu2e::CrvHitInfoReco> {
                                                         return vetoed_coincidences_sector(crvcoincs,trkfit_time); },{"crvcoincs","trkfit_time"})

                                                     .Define("absolute_min_dT",[](mu2e::TrackEvent trackEvent0, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)-> float {

                                                           if (crvcoincs.size() == 0)
                                                             return -9999;
                                                           else
                                                             return set_crv_absolute_min_dT(trackEvent0, crvcoincs, trkfit_time);

                                                     },{"trackEvent0","crvcoincs","trkfit_time"})
						     .Define("vetoed_coincs_standard",[](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)->std::vector<mu2e::CrvHitInfoReco> {
                                                         return vetoed_coincidences_standard(crvcoincs,trkfit_time); },{"crvcoincs","trkfit_time"})

						     );

    // N-1 filter nodes (preserving logic)
df_Nmin1_trkqual = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
        .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
                   float t0err, float t0err_cut, int nactive, float nactive_cut, int NST, float NST_cut, int NOPA, float NOPA_cut,
                   float trkfit_mom_R, float cut_ext_mom) -> bool {

	  bool passFirst = false;
	  if (NOPA_cut == -1)
	    passFirst = passFirst = (trkfit_time > demfit_t0_min_cut) && (trkfit_time < demfit_t0_max_cut) && (t0err < t0err_cut) && (nactive > nactive_cut) && (NST > NST_cut);
	  else
	    passFirst = (trkfit_time > demfit_t0_min_cut) && (trkfit_time < demfit_t0_max_cut) &&
	      (t0err < t0err_cut) && (nactive > nactive_cut) && (NST > NST_cut) && (NOPA == ((int) NOPA_cut));

	  bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
            return passFirst && passMom;
        },
        {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
         "nactive", "nactive_cut", "NST","NST_cut","NOPA","NOPA_cut", "trkfit_mom_R", "ext_mom_cut"})
    );

    // The rest of the N-1 and selection nodes are preserved with minimal changes for readability
    df_Nmin1_t0 = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						     .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
								float t0err, float t0err_cut, int nactive, float nactive_cut, int NST, float NST_cut, int NOPA, float NOPA_cut,
								float trkfit_mom_R, float cut_ext_mom) -> bool {
						       
						       bool passFirst = (trkquality > trkqual_cut) &&
							 (t0err < t0err_cut) && (nactive > nactive_cut) && (NST > NST_cut) && (NOPA == ((int)NOPA_cut)); 
	      
						       bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
						       return passFirst && passMom;
						     },

							     {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut","nactive", "nactive_cut", "NST","NST_cut","NOPA","NOPA_cut", "trkfit_mom_R", "ext_mom_cut"})
    );
							     

    df_Nmin1_t0err = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
							.Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
								   float t0err, float t0err_cut, int nactive, float nactive_cut, int NST, float NST_cut, int NOPA, float NOPA_cut,
								   float trkfit_mom_R, float cut_ext_mom) -> bool {
							  
							  bool passFirst = (trkquality > trkqual_cut) && (trkfit_time > demfit_t0_min_cut && trkfit_time < demfit_t0_max_cut) && (nactive > nactive_cut) && (NST > NST_cut) && (NOPA == ((int)NOPA_cut));
							  bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
							  return passFirst && passMom;
        },
 {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
         "nactive", "nactive_cut", "NST","NST_cut","NOPA","NOPA_cut", "trkfit_mom_R", "ext_mom_cut"})
    );

    df_Nmin1_nactive = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
      .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
		 float t0err, float t0err_cut, int nactive, float nactive_cut, int NST, float NST_cut, int NOPA, float NOPA_cut,
                   float trkfit_mom_R, float cut_ext_mom) -> bool {

            bool passFirst = (trkquality > trkqual_cut) && (trkfit_time > demfit_t0_min_cut && trkfit_time < demfit_t0_max_cut) &&
	      (t0err < t0err_cut) && (NST > NST_cut) && (NOPA == ((int)NOPA_cut));

            bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
            return passFirst && passMom;
        },
	       {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
         "nactive", "nactive_cut", "NST","NST_cut","NOPA","NOPA_cut", "trkfit_mom_R", "ext_mom_cut"})
	      );

    df_Nmin1_NST = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
        .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
                   float t0err, float t0err_cut, int nactive, float nactive_cut, int NST, float NST_cut, int NOPA, float NOPA_cut,
                   float trkfit_mom_R, float cut_ext_mom) -> bool {
                   

            bool passFirst = (trkquality > trkqual_cut) && (trkfit_time > demfit_t0_min_cut && trkfit_time < demfit_t0_max_cut) &&
	      (t0err < t0err_cut) && (nactive > nactive_cut) && (NOPA == ((int)NOPA_cut));
                            
            bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
            return passFirst && passMom;
        },
{"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
         "nactive", "nactive_cut", "NST","NST_cut","NOPA","NOPA_cut", "trkfit_mom_R", "ext_mom_cut"})
    );

df_Nmin1_NOPA = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						   .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
							      float t0err, float t0err_cut, int nactive, float nactive_cut, int NST, float NST_cut, int NOPA, float NOPA_cut,
							      float trkfit_mom_R, float cut_ext_mom) -> bool {
						     
						     
						     bool passFirst = (trkquality > trkqual_cut) && (trkfit_time > demfit_t0_min_cut && trkfit_time < demfit_t0_max_cut) &&
						       (t0err < t0err_cut) && (nactive > nactive_cut) && (NST > NST_cut);
						     
						     bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
						     return passFirst && passMom;
						   },
							   {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
							    "nactive", "nactive_cut", "NST","NST_cut","NOPA","NOPA_cut", "trkfit_mom_R", "ext_mom_cut"})
						   );

df_Nmin1_NST_and_NOPA = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
							   .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
								      float t0err, float t0err_cut, int nactive, float nactive_cut, int NST, float NST_cut, int NOPA, float NOPA_cut,
								      float trkfit_mom_R, float cut_ext_mom) -> bool {

            bool passFirst = (trkquality > trkqual_cut) && (trkfit_time > demfit_t0_min_cut && trkfit_time < demfit_t0_max_cut) &&
	      (t0err < t0err_cut) && (nactive > nactive_cut); 

            bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
            return passFirst && passMom;
        },
		  {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
		   "nactive", "nactive_cut", "NST","NST_cut","NOPA","NOPA_cut", "trkfit_mom_R", "ext_mom_cut"})
							       );



 ROOT::RDF::RNode trkcuts_node = *df_var_defn;
 
 // Allowlist of columns/operators for safety and typo protection
 const std::unordered_set<std::string> allowed_vars = {
   "trkquality", "trkpid", "nactive", "t0err", "NST", "NOPA", "trkfit_time",
   "demfit_t0_min_cut", "demfit_t0_max_cut", "trkqual_cut", "trkpid_cut",
   "nactive_cut", "t0err_cut", "NST_cut", "NOPA_cut"
 };
 const std::unordered_set<std::string> allowed_ops = {"<", "<=", ">", ">=", "==", "!=", "between"};
 
 struct DefaultCut { std::string expr; std::string label; };
 const std::unordered_map<std::string, DefaultCut> default_cuts = {
   {"trkqual", {"trkquality > trkqual_cut", "pass_trkqual"}},
   {"trkpid",  {"trkpid > trkpid_cut", "pass_trkpid"}},
   {"nactive", {"nactive > nactive_cut", "pass_nactive"}},
   {"t0err",   {"t0err < t0err_cut", "pass_t0err"}},
   {"NST",     {"NST > NST_cut", "pass_NST"}},
   {"NOPA",    {"(((int)NOPA_cut) < -0.5) || (NOPA == ((int)NOPA_cut))", "pass_NOPA"}},
   {"t0",      {"(trkfit_time > demfit_t0_min_cut) && (trkfit_time < demfit_t0_max_cut)", "pass_t0"}}
 };
 
 auto build_expr_from_spec = [&](const std::string& cut_name, const json& spec) -> std::pair<std::string,std::string> {
   if (!spec.contains("var") || !spec["var"].is_string()) {
     throw std::runtime_error("trk_cuts['" + cut_name + "'] missing string field 'var'");
   }
   if (!spec.contains("op") || !spec["op"].is_string()) {
     throw std::runtime_error("trk_cuts['" + cut_name + "'] missing string field 'op'");  
   }

   std::string var = spec["var"].get<std::string>();
   std::string op  = spec["op"].get<std::string>();
   std::string label = spec.value("label", std::string("pass_") + cut_name);
   if (!allowed_vars.count(var)) {
     throw std::runtime_error("trk_cuts['" + cut_name + "'].var not allowed: " + var);
   }
   if (!allowed_ops.count(op)) {
     throw std::runtime_error("trk_cuts['" + cut_name + "'].op not supported: " + op);    }
   const bool allow_any_if_negative = spec.value("allow_any_if_negative", false);
   const std::string control_var = spec.value("control_var", std::string(var) + "_cut");
   
   std::string expr;
   if (op == "between") {
     if (!spec.contains("min") || !spec.contains("max")) {
       throw std::runtime_error("trk_cuts['" + cut_name + "'] with op='between' requires 'min' and 'max'");
     }
     const double mn = spec["min"].get<double>();
     const double mx = spec["max"].get<double>();
     expr = "(" + var + " > " + fmt_num(mn) + ") && (" + var + " < " + fmt_num(mx) + ")";
   } else if (allow_any_if_negative) {
     std::string rhs;
     if (spec.contains("value_var")) {
       if (!spec["value_var"].is_string()) {
	 throw std::runtime_error("trk_cuts['" + cut_name + "'].value_var must be string");
       }
       const std::string value_var = spec["value_var"].get<std::string>();
       if (!allowed_vars.count(value_var)) {
	 throw std::runtime_error("trk_cuts['" + cut_name + "'].value_var not allowed: " + value_var);
       }
        rhs = "((int)" + value_var + ")";
     } else if (spec.contains("value")) {
       rhs = fmt_num(spec["value"].get<double>());
     } else {
       throw std::runtime_error("trk_cuts['" + cut_name + "'] requires 'value' or 'value_var'");
     }
     expr = "(((int)" + control_var + ") < -0.5) || (" + var + " " + op + " " + rhs + ")";
   } else {
     std::string rhs;
     if (spec.contains("value_var")) {
        if (!spec["value_var"].is_string()) {
          throw std::runtime_error("trk_cuts['" + cut_name + "'].value_var must be string");
        }
        const std::string value_var = spec["value_var"].get<std::string>();
        if (!allowed_vars.count(value_var)) {
          throw std::runtime_error("trk_cuts['" + cut_name + "'].value_var not allowed: " + value_var);
        }
        rhs = value_var;
     } else if (spec.contains("value")) {
       rhs = fmt_num(spec["value"].get<double>());
     } else {
       throw std::runtime_error("trk_cuts['" + cut_name + "'] requires 'value' or 'value_var'");
     }
      expr = var + " " + op + " " + rhs;
   }
   return {expr, label};
 };

 for (const auto& cut_name : trk_cut_order) {
   if (!trk_cut_specs.empty() && trk_cut_specs.count(cut_name)) {
     auto [expr, label] = build_expr_from_spec(cut_name, trk_cut_specs.at(cut_name));
     trkcuts_node = trkcuts_node.Filter(expr, label);
     continue;
    }
   auto it = default_cuts.find(cut_name);
   if (it == default_cuts.end()) {
     throw std::runtime_error("Unknown cut name in trk_cut_order (and no trk_cuts spec): " + cut_name);
    }
   trkcuts_node = trkcuts_node.Filter(it->second.expr, it->second.label);
 }
 
 
 df_pass_trk_cuts = std::make_shared<ROOT::RDF::RNode>(trkcuts_node);


df_pass_trk_cuts_coinc_time_cuts = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
                                                                     .Filter([](float trkquality, float trkqual_cut) -> bool { return trkquality > trkqual_cut; }, {"trkquality", "trkqual_cut"}, {"pass_trkqual"})
                                                                     .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut) -> bool {
                                                                       return (trkfit_time > demfit_t0_min_cut) && (trkfit_time < demfit_t0_max_cut);
                                                                     }, {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut"}, {"pass_t0"})
                                                                     .Filter([](float t0err, float t0err_cut) -> bool { return t0err < t0err_cut; }, {"t0err", "t0err_cut"}, {"pass_t0err"})
                                                                     .Filter([](int nactive, float nactive_cut) -> bool { return nactive > nactive_cut; }, {"nactive", "nactive_cut"}, {"pass_nactive"})
                                                                     // NST                                                                   
                                                                     // NOPA                                                                  
                                                                     .Filter([](int NST, float NST_cut) -> bool { return NST > NST_cut; }, {"NST", "NST_cut"}, {"pass_NST"})
                                                                     .Filter([](int NOPA, float NOPA_cut) -> bool {

                                                                       if (((int) NOPA_cut) < -0.5)
                                                                         return true;
                                                                       else
                                                                         return NOPA ==((int) NOPA_cut);
                                                                     }, {"NOPA", "NOPA_cut"}, {"pass_NOPA"})
								 .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time) -> bool{
                                                                       if (crvcoincs.size() == 0)
                                                                         return true;
                                                                       else
                                                                         {
                                                                           return all_coinc_pass_crv_start_end_time_cut(crvcoincs);
                                                                         }

                                                                     },
                                                                       {"crvcoincs_reco","trkfit_time"},{"pass crv start and end time cuts"})
                                                                     );



    df_pass_trk_cuts_coinc_cuts = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
								     .Filter([](float trkquality, float trkqual_cut) -> bool { return trkquality > trkqual_cut; }, {"trkquality", "trkqual_cut"}, {"pass_trkqual"})
								     .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut) -> bool {
								       return (trkfit_time > demfit_t0_min_cut) && (trkfit_time < demfit_t0_max_cut);
								     }, {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut"}, {"pass_t0"})
								     .Filter([](float t0err, float t0err_cut) -> bool { return t0err < t0err_cut; }, {"t0err", "t0err_cut"}, {"pass_t0err"})
								     .Filter([](int nactive, float nactive_cut) -> bool { return nactive > nactive_cut; }, {"nactive", "nactive_cut"}, {"pass_nactive"})
								     // NST             
								     // NOPA            
								     .Filter([](int NST, float NST_cut) -> bool { return NST > NST_cut; }, {"NST", "NST_cut"}, {"pass_NST"})
								     .Filter([](int NOPA, float NOPA_cut) -> bool {
								       
								       if (((int) NOPA_cut) < -0.5)
									 return true;
								       else
									 return NOPA ==((int) NOPA_cut);
								     }, {"NOPA", "NOPA_cut"}, {"pass_NOPA"})
								     .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time) -> bool {
								       if (crvcoincs.size() == 0)
									 return true;
								       else
									 {
									   mu2e::CrvHitInfoReco crvcoinc = find_trigger_crvcoinc(crvcoincs,trkfit_time);
									   
									   return coinc_pass_crv_quality_cut(crvcoinc);
									 }
								       
								     },
								       {"crvcoincs_reco","trkfit_time"},{"pass crv quality cuts"})
								     .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time) -> bool{
								       if (crvcoincs.size() == 0)
									 return true;
								       else
									 {
									   return all_coinc_pass_crv_start_end_time_cut(crvcoincs);
									 }
								       
								     },
								       {"crvcoincs_reco","trkfit_time"},{"pass crv start and end time cuts"})
								     );

df_pass_all_cuts = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						      .Filter([](float trkquality, float trkqual_cut) -> bool { return trkquality > trkqual_cut; }, {"trkquality", "trkqual_cut"}, {"pass_trkqual"})
						      .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut)-> bool {
							return (trkfit_time > demfit_t0_min_cut) && (trkfit_time < demfit_t0_max_cut);
						      }, {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut"}, {"pass_t0"})
						      .Filter([](float t0err, float t0err_cut) -> bool { return t0err < t0err_cut; }, {"t0err", "t0err_cut"}, {"pass_t0err"})
						      .Filter([](int nactive, float nactive_cut) -> bool { return nactive > nactive_cut; }, {"nactive", "nactive_cut"}, {"pass_nactive"})
						      .Filter([](int NST, float NST_cut) -> bool { return NST > NST_cut; }, {"NST","NST_cut"}, {"pass_NST"})
						      .Filter([](int NOPA, float NOPA_cut) -> bool {
							
							if (((int) NOPA_cut) < -0.5)
							  return true;
							else
							  return NOPA == ((int) NOPA_cut);
						      }, {"NOPA", "NOPA_cut"}, {"pass_NOPA"})
						      .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time) -> bool{
							if (crvcoincs.size() == 0)
							  return true;
							else
							  {
							    mu2e::CrvHitInfoReco crvcoinc = find_trigger_crvcoinc(crvcoincs,trkfit_time);
							    
							    return coinc_pass_crv_quality_cut(crvcoinc);
							  }
							
						      },
							{"crvcoincs_reco","trkfit_time"},{"pass crv quality cuts"})
						      .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time) -> bool{
							if (crvcoincs.size() == 0)
							  return true;
							else
							  {
							    return all_coinc_pass_crv_start_end_time_cut(crvcoincs);
							  }
							
						      },
							{"crvcoincs_reco","trkfit_time"},{"pass crv start and end time cuts"})
						      
						      .Filter([](float trkfit_mom_R)-> bool { return (trkfit_mom_R > 85); },{"trkfit_mom_R"},{"pass widest mom"})
						      .Filter([](float trkfit_mom_R)-> bool { return (trkfit_mom_R > 100 && trkfit_mom_R < 110); },{"trkfit_mom_R"},{"pass ext sig mom"})
						      .Filter([](float trkfit_mom_R)-> bool { return (trkfit_mom_R > 103.6 && trkfit_mom_R < 104.9); },{"trkfit_mom_R"},{"pass signal mom"})
						      );





// Constructor done
}
