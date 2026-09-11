/*
  EventWide2025.cc
  Author: Natalie Harrison
  Date: 2026-07-29

  Description:
    Implementation of the EventWide2025 class constructor which builds an RDataFrame
    transformation and filtering pipeline for electron/muon track selection in the Mu2e experiment.

    The constructor orchestrates a multi-stage selection process:
      1. JSON Configuration: Loads cut parameters from ../cuts/<selection>.json with sensible defaults
      2. Trigger Filtering: Requires specified trigger bits (CPR, APR, TPR TrkDe 80m70p)
      3. TrackEvent Creation: Constructs TrackEvent objects from raw detector data via makeTrackEvent()
      4. Upstream Rejection: Removes upstream tracks
      5. Track PID Selection: Applies particle ID cuts (electron/muon) and enforces exactly one track
      6. Variable Definition: Extracts scalar quantities from TrackEvent for analysis (momentum, timing, geometry, etc.)
      7. Track Quality Cuts: Progressive application of kinematic and quality cuts (configurable via JSON or defaults)
      8. CRV Timing Cuts: Applies Cosmic Ray Veto timing windows on trigger and all coincidences
      9. Momentum Cuts: Final signal/extension momentum range selections

  Key Responsibilities:
    - Parse JSON cut specifications from ../cuts/<selection>.json with fallback to permissive defaults
    - Define RDF columns for all cut parameters (nactive_cut, demfit_t0_min_cut, trkpid_cut, etc.)
    - Build TrackEvent vector per event via Define("tracksEvent", makeTrackEvent(...))
    - Apply progressive Filters to create analysis-stage RDF nodes
    - Support both hardcoded default cuts and JSON-driven configurable cuts
    - Provide diagnostic output of cut order and specifications
    - Handle JSON parsing errors gracefully with informative warnings

  RDF Node Pipeline:
    df_root                           (input ROOT::RDF::RNode)
    └─ df_cuts                        (cut constants defined)
    └─ df_pass_trigger_bits           (trigger bit filtering)
    └─ df_event                       (TrackEvent creation, require ≥1 track)
    └─ df_pass_upstream               (upstream rejection, require ≥1 track)
    └─ df_pass_trkpid                 (PID selection, require exactly 1 track)
    └─ df_var_defn                    (scalar variable extraction)
    └─ df_pass_trk_cuts               (track quality cuts in configurable order)
    └─ df_pass_trk_cuts_coinc_time_cuts (CRV timing windows)
    └─ df_pass_all_cuts               (momentum range selections)

  Configuration (JSON):
    "cut_nactive", "cut_t0err", "cut_trkqual", "cut_trkpid", "cut_NST", "cut_NOPA", etc.
    "cut_demfit_t0_min", "cut_demfit_t0_max", "cut_min_tandip", "cut_max_tandip"
    "cut_upstream", "cut_lh_maxr_min", "cut_lh_maxr_max", "cut_d0"
    
    Optional JSON sections:
    - "trk_cuts": Object mapping cut names to {var, op, value/value_var, min/max, label, allow_any_if_negative}
    - "trk_cut_order": Array specifying the order in which cuts are applied (default: trkqual, trkpid, nactive, ...)

  Supported Cut Operators:
    - "<", "<=", ">", ">=", "==", "!="
    - "between" (requires min/max bounds)
    - Special: allow_any_if_negative flag permits any value when control variable < -0.5

  Default Track Type:
    - "electron" → requested_trkpid = 11 (PDG code for e⁻)
    - "muon"     → requested_trkpid = 13 (PDG code for mu⁻)

  Output Columns (Sample):
    trkfit_mom_R, trkfit_momerr, trkfit_time, t0err, nactive, nhits, lh_maxr, lh_d0, lh_tandip,
    trkquality, NST, NOPA, calo_E, calo_dt, momres, mc_p_entrance, trk_p_entrance, event_num,
    min_dT, absolute_min_dT, trkpid_score, vetoed_coincs_sector, vetoed_coincs_standard

  Maintainership Notes:
    - If adding/removing cut keys in JSON, update the corresponding Define() calls and default_cuts map
    - If TrackEvent interface changes, update accessor calls (get_*() methods) in df_var_defn
    - If new RDF nodes are added to the pipeline, update the node sequence documentation above
    - JSON parsing uses .value(key, default) for robustness; invalid JSON defaults to permissive cuts
    - Cut order is controlled by trk_cut_order vector and can be customized via JSON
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
  float tandip_min_cut = -999;
  float tandip_max_cut = -999;
  float trkqual_cut = -999;
  float trkpid_cut = -1;
  float t0err_cut = 9999;
  float sig_mom_cut = -1;
  float ext_mom_cut = -1;
  float upstream_cut = -1;
  float NST_cut = -1;
  float NOPA_cut = -1;
  float lh_maxr_min_cut = -999;
  float lh_maxr_max_cut = -999;
  float d0_cut = -999;
  float coincidence_cut = -999;
  
  // cut name -> JSON spec for configurable variable/operator/value
  std::unordered_map<std::string, json> trk_cut_specs;

  auto fmt_num = [](double x) {
    std::ostringstream os; os << std::setprecision(16) << x; return os.str();
  };

  std::vector<std::string> trk_cut_order = {
    "trkqual",
    "trkpid_score",
    "nactive",
    "t0err",
    "NST",
    "NOPA",
    "trkfit_time",
    "lh_tandip",
    "lh_d0",
    "lh_maxr"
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
      tandip_min_cut = config.value("cut_min_tandip", tandip_min_cut);
      tandip_max_cut = config.value("cut_max_tandip", tandip_max_cut);
      t0err_cut = config.value("cut_t0err", t0err_cut);
      trkqual_cut = config.value("cut_trkqual", trkqual_cut);
      trkpid_cut = config.value("cut_trkpid", trkpid_cut);
      upstream_cut = config.value("cut_upstream", upstream_cut);
      NST_cut = config.value("cut_NST", NST_cut);
      NOPA_cut = config.value("cut_NOPA", NOPA_cut);
      lh_maxr_min_cut = config.value("cut_lh_maxr_min", lh_maxr_min_cut);
      lh_maxr_max_cut = config.value("cut_lh_maxr_max", lh_maxr_max_cut);
      d0_cut = config.value("cut_d0", d0_cut);
      coincidence_cut = config.value("cut_coincidence", coincidence_cut);
      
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
  }

  
  // Print chosen cuts (concise)
  /*  std::cout << "Cuts loaded for selection '" << selection << "': "
	    << "nactive>=" << nactive_cut << ", t0_min=" << demfit_t0_min_cut
	    << ", t0_max=" << demfit_t0_max_cut << ", t0err<" << t0err_cut
	    << ", trkqual>=" << trkqual_cut << ", NST>" << NST_cut << ", NOPA==" << NOPA_cut << std::endl;
  */
  
  // Determine track pid to request
  int track_pid = -1;
  if (track_Type == "muon") track_pid = 13;
  else if (track_Type == "electron") track_pid = 11;
  
  // Node for custom cuts: define cut constants on the RDF node
  df_cuts = std::make_shared<ROOT::RDF::RNode>((*df_root)
        .Define("nactive_cut", [nactive_cut] { return nactive_cut; })
					       .Define("demfit_t0_min_cut", [demfit_t0_min_cut] { return demfit_t0_min_cut; })
					       .Define("demfit_t0_max_cut", [demfit_t0_max_cut] { return demfit_t0_max_cut; })
					       .Define("tandip_min_cut", [tandip_min_cut] { return tandip_min_cut; })
					       .Define("tandip_max_cut", [tandip_max_cut] { return tandip_max_cut; })
					       .Define("t0err_cut", [t0err_cut] { return t0err_cut; })
					       .Define("trkqual_cut", [trkqual_cut] { return trkqual_cut; })
					       .Define("trkpid_cut", [trkpid_cut] { return trkpid_cut; })
					       .Define("sig_mom_cut", [sig_mom_cut] { return sig_mom_cut; })
					       .Define("ext_mom_cut", [ext_mom_cut] { return ext_mom_cut; })
					       .Define("upstream_cut", [upstream_cut] { return upstream_cut; })
					       .Define("NST_cut", [NST_cut] { return NST_cut; })
					       .Define("NOPA_cut", [NOPA_cut] { return NOPA_cut; })
					       .Define("requested_trkpid", [track_pid] { return track_pid; })
					       .Define("lh_maxr_min_cut", [lh_maxr_min_cut] { return lh_maxr_min_cut; })
					       .Define("lh_maxr_max_cut", [lh_maxr_max_cut] { return lh_maxr_max_cut; })
					       .Define("d0_cut", [d0_cut] { return d0_cut; })
					       .Define("coincidence_cut",[coincidence_cut] { return coincidence_cut; })
					       );
						   
  // Build tracksEvent and subsequent filters/nodes (preserve original logic)
  df_event = std::make_shared<ROOT::RDF::RNode>((*df_cuts)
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
							   const ROOT::VecOps::RVec<Int_t>& track_goodfit,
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
							   const ROOT::VecOps::RVec<Bool_t>& trk_opainter,const ROOT::VecOps::RVec<Float_t>& plane_primary_x, const ROOT::VecOps::RVec<Float_t>& plane_primary_y, const ROOT::VecOps::RVec<Float_t>& plane_primary_z, const ROOT::VecOps::RVec<Float_t>& plane_pos_x, const ROOT::VecOps::RVec<Float_t>& plane_pos_y, const ROOT::VecOps::RVec<Float_t>& plane_pos_z,
							   const ROOT::VecOps::RVec<Float_t>& trkpid
							   ) -> std::vector<mu2e::TrackEvent> {
							  
							  return makeTrackEvent(trkmcsim, trksegsmc, trkSegsInfo, loopHelixInfo,
										nhits, nactive, trkqual, trk_status,
										event_num, event_run, event_subrun, track_pdg,
										sectorNumber, track_fitcon, track_goodfit, track_nmatactive,
										track_nnullambig, calo_edep, calo_dt,trkmc_nstup, trkmc_nstdown, trkmc_nipaup, trkmc_nipadown,trk_nstup, trk_nstdown, trk_nipaup, trk_nipadown, trk_opainter, trkpid);
							},
							{"trkmcsim", "trksegsmc", "trksegs", "trksegpars_lh",
							 "trk.nhits", "trk.nactive", "trkqual.result", "trk.status",
							 "event", "run", "subrun", "trk.pdg", "crvsummarymc.sectorNumber",
							 "trk.fitcon", "trk.goodfit","trk.nmatactive", "trk.nnullambig",
							 "trkcalohit.edep", "trkcalohit.dt","trkmc.nstup","trkmc.nstdown","trkmc.nipaup","trkmc.nipadown","trk.nstup","trk.nstdown","trk.nipaup","trk.nipadown","trk.opainter","crvcoincsmcplane.primary.fCoordinates.fX","crvcoincsmcplane.primary.fCoordinates.fY","crvcoincsmcplane.primary.fCoordinates.fZ","crvcoincsmcplane.pos.fCoordinates.fX","crvcoincsmcplane.pos.fCoordinates.fY","crvcoincsmcplane.pos.fCoordinates.fZ","trkpid.result"})
						// have a filter here for track passing through entrance of tracker.
						.Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool { return tracksEvent.size() > 0; },
							{"tracksEvent"}, {"passConstruction"})
						);


  df_pass_entrance = std::make_shared<ROOT::RDF::RNode>((*df_event)
							.Define("tracksEvent_pass_entrance",[](const std::vector<mu2e::TrackEvent>& tracksEvent) -> std::vector<mu2e::TrackEvent> {
							    return tracks_pass_entrance(tracksEvent);
							  },{"tracksEvent"})
							.Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool { return tracksEvent.size() > 0; },
                {"tracksEvent_pass_entrance"}, {"pass_entrance"})
    );

  df_is_electron = std::make_shared<ROOT::RDF::RNode>((*df_pass_entrance)
                                                        .Define("tracksEvent_is_electron",
                                                          [](const std::vector<mu2e::TrackEvent>& tracksEvent) -> std::vector<mu2e::TrackEvent> {
                                                              return tracks_is_electron(tracksEvent);
                                                          },
                                                          {"tracksEvent_pass_entrance"})
                                                        .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool { return tracksEvent.size() > 0; },
                {"tracksEvent_is_electron"}, {"pass_is_electron"})
    );


    // progressive filters and definitions (preserve original RDF pipeline)
    df_pass_downstream = std::make_shared<ROOT::RDF::RNode>((*df_is_electron)
							  .Define("tracksEvent_pass_downstream", [](const std::vector<mu2e::TrackEvent>& tracksEvent) -> std::vector<mu2e::TrackEvent> {
            return tracks_pass_downstream(tracksEvent);
        }, {"tracksEvent_is_electron"})
        .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool { return tracksEvent.size() > 0; },
                {"tracksEvent_pass_downstream"}, {"pass_is_downstream"})
    );

    
    // is trigger                                                                  
    /*
    df_pass_trigger_bits = std::make_shared<ROOT::RDF::RNode>((*df_pass_downstream)                                            .Filter([](bool trig_cpr_TrkDe_80m70p, bool trig_apr_TrkDe_80m70p, bool trig_tpr_TrkDe_80m70p)-> bool { return trig_cpr_TrkDe_80m70p && trig_tpr_TrkDe_80m70p && trig_apr_TrkDe_80m70p; }, {"trig_cpr_TrkDe_80m70p","trig_apr_TrkDe_80m70p","trig_tpr_TrkDe_80m70p"},{"pass trigger bits"}));
    */

    /*
    
    df_pass_trigger_bits = std::make_shared<ROOT::RDF::RNode>(
							      (*df_pass_downstream)
							      .Filter(
								      [](bool trig_cpr_TrkDe_80m70p, bool trig_apr_TrkDe_80m70p) -> bool {
									return trig_cpr_TrkDe_80m70p || trig_apr_TrkDe_80m70p;
								      },
								      {"trig_cpr_TrkDe_80m70p", "trig_apr_TrkDe_80m70p"},
								      {"pass trigger bits"}
								      )
							      );
    
    */
    //    df_pass_upstream_veto = std::make_shared<ROOT::RDF::RNode>((*df_pass_trigger_bits)
    df_pass_upstream_veto = std::make_shared<ROOT::RDF::RNode>((*df_pass_downstream)
							       .Define("tracksEvent_pass_upstream_veto",[](const std::vector<mu2e::TrackEvent>& tracksEvent) -> std::vector<mu2e::TrackEvent> { 
								   return tracks_pass_upstream_veto(tracksEvent);
								 },{"tracksEvent_pass_downstream"})
							       .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool { return tracksEvent.size() > 0; },
                {"tracksEvent_pass_upstream_veto"}, {"pass_upstream_veto"})
    );


    df_pass_multitrk_veto = std::make_shared<ROOT::RDF::RNode>((*df_pass_upstream_veto)
							       .Define("tracksEvent_pass_multitrk_veto",[](const std::vector<mu2e::TrackEvent>& tracksEvent) -> std::vector<mu2e::TrackEvent> {
								   return tracks_pass_multitrack(tracksEvent);
								 },{"tracksEvent_pass_upstream_veto"})
							       .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool { return tracksEvent.size() > 0; },
                {"tracksEvent_pass_multitrk_veto"}, {"pass_multitrk_veto"})
    );


    // at this point, the ntuples are Event level and can contain multiple tracks per event. 
    // make_optimization_ntuples_configurable_Version2 takes these ntuples and optimizes cuts on the tracks and then flattens the ntuples once using trkpid to find electrons and remove events with multiple electrons. 

    // in df_pass_trkpid, once a trkpid is applied, a requirement is force that one electron track be present, only one. 
    /*
    df_pass_trkpid = std::make_shared<ROOT::RDF::RNode>((*df_pass_multitrk_veto)
        .Define("tracksEvent_pass_trkpid", [](const std::vector<mu2e::TrackEvent>& tracksEvent, int requested_trkpid, float trkpid_cut) -> std::vector<mu2e::TrackEvent> {
            return tracks_pass_trkpid(tracksEvent, requested_trkpid, trkpid_cut);
        }, {"tracksEvent_pass_multitrk_veto", "requested_trkpid", "trkpid_cut"})
        .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool { return tracksEvent.size() == 1; },
                {"tracksEvent_pass_trkpid"}, {"pass_trkpid"})
    );
    */
    
    df_var_defn = std::make_shared<ROOT::RDF::RNode>((*df_pass_multitrk_veto)
        .Define("trackEvent0", [](const std::vector<mu2e::TrackEvent>& tracksEvent) -> mu2e::TrackEvent { return tracksEvent.at(0); }, {"tracksEvent_pass_multitrk_veto"})
        .Define("trkfit_mom_R", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_trkfit_mom().R(); }, {"trackEvent0"})
        .Define("trkfit_momerr", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_trkfit_momerr(); }, {"trackEvent0"})
        .Define("trkfit_time", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_trkfit_time(); }, {"trackEvent0"})
        .Define("t0err", [](mu2e::TrackEvent trackEvent0) -> float { return trackEvent0.get_t0err(); }, {"trackEvent0"})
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

						     // Example: pull TMVA score from trkpid RVec<MVAResultInfo>
						      .Define("trkpid_score", [](mu2e::TrackEvent t)->float { return t.get_trkpid_score(); }, {"trackEvent0"})
						     
						     .Define("absolute_min_dT",[](mu2e::TrackEvent trackEvent0, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)-> float {

                                                           if (crvcoincs.size() == 0)
                                                             return -9999;
                                                           else
                                                             return set_crv_absolute_min_dT(trackEvent0, crvcoincs, trkfit_time);

                                                     },{"trackEvent0","crvcoincs","trkfit_time"})
						     .Define("vetoed_coincs_standard",[](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)->std::vector<mu2e::CrvHitInfoReco> {
                                                         return vetoed_coincidences_standard(crvcoincs,trkfit_time); },{"crvcoincs","trkfit_time"})

						     );

 ROOT::RDF::RNode trkcuts_node = *df_var_defn;
 
 // Allowlist of columns/operators for safety and typo protection
 const std::unordered_set<std::string> allowed_vars = {
   "trkquality", "trkpid_score", "nactive", "t0err", "NST", "NOPA", "trkfit_time","lh_tandip",
   "demfit_t0_min_cut", "demfit_t0_max_cut", "tandip_min_cut","tandip_max_cut","trkqual_cut", "trkpid_cut",
   "nactive_cut", "t0err_cut", "NST_cut", "NOPA_cut", "lh_d0", "lh_maxr", "lh_maxr_min_cut", "lh_maxr_max_cut", "d0_cut"
 };
 const std::unordered_set<std::string> allowed_ops = {"<", "<=", ">", ">=", "==", "!=", "between"};
 
 struct DefaultCut { std::string expr; std::string label; };
 const std::unordered_map<std::string, DefaultCut> default_cuts = {
   {"trkpid_score",  {"trkpid_score > trkpid_cut", "pass_trkpid"}},
   {"lh_tandip",      {"(lh_tandip > tandip_min_cut) && (lh_tandip < tandip_max_cut)", "pass_tandip"}},
   {"NST",     {"NST > NST_cut", "pass_NST"}},
   {"NOPA",    {"(((int)NOPA_cut) < -0.5) || (NOPA == ((int)NOPA_cut))", "pass_NOPA"}},
   {"trkqual", {"trkquality > trkqual_cut", "pass_trkqual"}},
   {"nactive", {"nactive > nactive_cut", "pass_nactive"}},
   {"t0err",   {"t0err < t0err_cut", "pass_t0err"}},
   {"lh_maxr",      {"(lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut)", "pass_maxr"}},
   {"lh_d0",   {"abs(lh_d0) < d0_cut", "pass_d0"}}
   
 };
 
 auto build_expr_from_spec = [&](const std::string& cut_name, const json& spec) -> std::pair<std::string,std::string> {
   // Optional raw expression mode:
   // { "expr": "abs(lh_d0) < d0_cut", "label": "pass_d0_abs" }
   // Safe-guarded by token allowlist.
   if (spec.contains("expr")) {
     if (!spec["expr"].is_string()) {
       throw std::runtime_error("trk_cuts['" + cut_name + "'].expr must be string");
     }
     const std::string expr = spec["expr"].get<std::string>();
     const std::string label = spec.value("label", std::string("pass_") + cut_name);

     // Tokenize identifiers and ensure each identifier is allowed (or function name we permit).
     static const std::unordered_set<std::string> allowed_funcs = {"abs", "fabs"};
     static const std::unordered_set<std::string> allowed_keywords = {"true", "false"};

     auto is_ident_start = [](char c)->bool {
       return (c=='_') || (c>='A' && c<='Z') || (c>='a' && c<='z');
     };
     auto is_ident_char = [&](char c)->bool {
       return is_ident_start(c) || (c>='0' && c<='9');
     };

     for (size_t i = 0; i < expr.size(); ) {
       if (!is_ident_start(expr[i])) { ++i; continue; }
       size_t j = i + 1;
       while (j < expr.size() && is_ident_char(expr[j])) ++j;
       const std::string tok = expr.substr(i, j - i);

       if (!allowed_vars.count(tok) &&
           !allowed_funcs.count(tok) &&
           !allowed_keywords.count(tok)) {
         throw std::runtime_error("trk_cuts['" + cut_name + "'].expr uses non-allowed token: " + tok);
       }
       i = j;
     }


     
     return {expr, label};
   }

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

      auto read_bound = [&](const json& jv, const std::string& field) -> std::string {
        if (jv.is_number()) {
          return fmt_num(jv.get<double>());
        }
        if (jv.is_string()) {
          const std::string name = jv.get<std::string>();
          if (!allowed_vars.count(name)) {
            throw std::runtime_error("trk_cuts['" + cut_name + "']." + field + " var not allowed: " + name);
          }
          return name; // expression variable                                         
        }
        throw std::runtime_error("trk_cuts['" + cut_name + "']." + field + " must be number or string");
      };
   
      const std::string mn = read_bound(spec["min"], "min");
      const std::string mx = read_bound(spec["max"], "max");
      expr = "(" + var + " > " + mn + ") && (" + var + " < " + mx + ")";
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


 std::cout << "[df_pass_trk_cuts] cut order: ";
for (size_t i = 0; i < trk_cut_order.size(); ++i) {
  std::cout << trk_cut_order[i] << (i + 1 < trk_cut_order.size() ? ", " : "\n");
}

for (const auto& cut_name : trk_cut_order) {
  if (!trk_cut_specs.empty() && trk_cut_specs.count(cut_name)) {
    const auto& spec = trk_cut_specs.at(cut_name);

    std::cout << "  - " << cut_name << " [JSON]";

    if (spec.contains("expr")) {
      std::cout << " expr=" << spec["expr"].get<std::string>();
      if (spec.contains("label")) std::cout << ", label=" << spec["label"].get<std::string>();
      std::cout << "\n";
      continue;
    }

    std::cout << " var=" << spec.value("var", "<missing>")
              << ", op=" << spec.value("op", "<missing>");

    
    if (spec.contains("value_var")) std::cout << ", value_var=" << spec["value_var"].get<std::string>();
    if (spec.contains("value"))     std::cout << ", value=" << spec["value"];
    if (spec.contains("min"))       std::cout << ", min=" << spec["min"];
    if (spec.contains("max"))       std::cout << ", max=" << spec["max"];
    if (spec.contains("label"))     std::cout << ", label=" << spec["label"].get<std::string>();
    std::cout << "\n";
  } else {
    std::cout << "  - " << cut_name << " [default]\n";
  }
}
 
 
// apply all the track cuts. the default ordering was listed but you can specify your own in the json file
 df_pass_trk_cuts = std::make_shared<ROOT::RDF::RNode>(trkcuts_node);


 // crv applied here. try applying your own CRV
 // study events that make the signal region
 df_pass_crv = std::make_shared<ROOT::RDF::RNode>((*df_pass_trk_cuts)
						  .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, mu2e::CrvHitInfoReco crvcoinc, std::vector<mu2e::CrvHitInfoMC>& crvcoincsmc, float trkfit_time) -> bool {
                                                                        if (crvcoincs.size() == 0)
                                                                          return true;
                                                                        else
                                                                          return pass_sector_crv_time_cut_standard(crvcoincs,trkfit_time);
                                                                      },{"crvcoincs","trigger_crvcoinc","crvcoincs_mc","trkfit_time"},{"pass crv timing"})
                                                                      );

 
 df_pass_trk_cuts_coinc_time_cuts = std::make_shared<ROOT::RDF::RNode>((*df_pass_crv)
								       .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time, float cutoff) -> bool{
                                                                       if (crvcoincs.size() == 0)
                                                                         return true;
                                                                       else
                                                                         {
                                                                           return all_coinc_pass_crv_start_end_time_cut(crvcoincs, cutoff);
                                                                         }

                                                                     },
									 {"crvcoincs","trkfit_time","coincidence_cut"},{"pass crv start and end time cuts"})
								       );



 df_pass_all_cuts = std::make_shared<ROOT::RDF::RNode>((*df_pass_trk_cuts_coinc_time_cuts)
						       .Filter([](float trkfit_mom_R)-> bool { return (trkfit_mom_R > 85); },{"trkfit_mom_R"},{"pass widest mom"})
						       .Filter([](float trkfit_mom_R)-> bool { return (trkfit_mom_R > 100 && trkfit_mom_R < 110); },{"trkfit_mom_R"},{"pass ext sig mom"})
						       .Filter([](float trkfit_time)-> bool { return (trkfit_time > 450 && trkfit_time < 1650); },{"trkfit_time"},{"pass 450 < t0 < 1650"})
						       .Filter([](float trkfit_time)-> bool { return (trkfit_time > 540 && trkfit_time < 1650); },{"trkfit_time"},{"pass 540 < t0 < 1650"})
						       .Filter([](float trkfit_time)-> bool { return (trkfit_time > 640 && trkfit_time < 1650); },{"trkfit_time"},{"pass 640 < t0 < 1650"})
						       .Filter([](float trkfit_mom_R)-> bool { return (trkfit_mom_R > 103.34 && trkfit_mom_R < 104.74); },{"trkfit_mom_R"},{"pass signal mom"})
						       );





// Constructor done
}
