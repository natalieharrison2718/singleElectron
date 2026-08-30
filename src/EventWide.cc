/*
  EventWide.cc
  Author: Natalie Harrison
  Date: 2025-12-01

  Description:
    Implementation of the EventWide class constructor which builds the RDataFrame
    transformation/filter pipeline used by truthPDGEventWide_all.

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
#include "EventWide.hh"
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

using namespace mu2e;
using nlohmann::json;

EventWide::EventWide(std::shared_ptr<ROOT::RDF::RNode> rootdf,
                     std::string track_Type,
                     std::string selection,
                     std::string crvTimeSelection)
{
    gErrorIgnoreLevel = kError;

    // determine CRV time cut
    int crvTimeCut = 0;
    if (crvTimeSelection == "dt150") crvTimeCut = 2;
    else crvTimeCut = 0;

    // initial RNode
    df_root = rootdf;

    // default cut values
    float nactive_cut = -1;
    float demfit_t0_min_cut = -999;
    float demfit_t0_max_cut = -999;
    float lh_maxr_min_cut = -999;
    float lh_maxr_max_cut = -999;
    float d0_cut = -999;
    float tandip_min_cut = -999;
    float tandip_max_cut = -999;
    float trkqual_cut = -999;
    float trkpid_cut = -1;
    float t0err_cut = 9999;
    float sig_mom_cut = -1;
    float ext_mom_cut = -1;
    float upstream_cut = -1;
    float mc_p_diff_cut = -1;
    float goodmomres_cut = -1;
    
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
            lh_maxr_min_cut = config.value("cut_lh_maxr_min", lh_maxr_min_cut);
            lh_maxr_max_cut = config.value("cut_lh_maxr_max", lh_maxr_max_cut);
            d0_cut = config.value("cut_d0", d0_cut);
            tandip_min_cut = config.value("cut_min_tandip", tandip_min_cut);
            tandip_max_cut = config.value("cut_max_tandip", tandip_max_cut);
            trkqual_cut = config.value("cut_trkqual", trkqual_cut);
            trkpid_cut = config.value("cut_trkpid", trkpid_cut);
	    upstream_cut = config.value("cut_upstream", upstream_cut);
            mc_p_diff_cut = config.value("cut_mc_momentum_front_end_diff", mc_p_diff_cut);
            goodmomres_cut = config.value("cut_goodmomres", goodmomres_cut);
            sig_mom_cut = config.value("cut_sig_mom", sig_mom_cut);
            ext_mom_cut = config.value("cut_ext_mom", ext_mom_cut);
	    t0err_cut = config.value("cut_t0err", t0err_cut);
	    
        } catch (const std::exception& e) {
            std::cerr << "Error parsing cuts JSON '" << jsonName << "': " << e.what()
                      << ". Using default (permissive) cuts." << std::endl;
        }
    }

    // Print chosen cuts (concise)
    std::cout << "Cuts loaded for selection '" << selection << "': "
              << "nactive=" << nactive_cut << ", t0_min=" << demfit_t0_min_cut
              << ", t0_max=" << demfit_t0_max_cut 
              << ", trkqual=" << trkqual_cut << ", lh_maxr_min=" << lh_maxr_min_cut
              << ", lh_maxr_max=" << lh_maxr_max_cut << ", d0=" << d0_cut << std::endl;

    // Determine track pid to request
    int track_pid = -1;
    if (track_Type == "muon") track_pid = 13;
    else if (track_Type == "electron") track_pid = 11;

    // Node for custom cuts: define cut constants on the RDF node
    df_cuts = std::make_shared<ROOT::RDF::RNode>((*df_root)
        .Define("nactive_cut", [nactive_cut] { return nactive_cut; })
        .Define("demfit_t0_min_cut", [demfit_t0_min_cut] { return demfit_t0_min_cut; })
        .Define("demfit_t0_max_cut", [demfit_t0_max_cut] { return demfit_t0_max_cut; })
        .Define("lh_maxr_min_cut", [lh_maxr_min_cut] { return lh_maxr_min_cut; })
        .Define("lh_maxr_max_cut", [lh_maxr_max_cut] { return lh_maxr_max_cut; })
        .Define("d0_cut", [d0_cut] { return d0_cut; })
        .Define("t0err_cut", [t0err_cut] { return t0err_cut; })
        .Define("tandip_min_cut", [tandip_min_cut] { return tandip_min_cut; })
        .Define("tandip_max_cut", [tandip_max_cut] { return tandip_max_cut; })
        .Define("trkqual_cut", [trkqual_cut] { return trkqual_cut; })
        .Define("trkpid_cut", [trkpid_cut] { return trkpid_cut; })
        .Define("crvTimeCut", [crvTimeCut] { return crvTimeCut; })
        .Define("sig_mom_cut", [sig_mom_cut] { return sig_mom_cut; })
        .Define("ext_mom_cut", [ext_mom_cut] { return ext_mom_cut; })
        .Define("upstream_cut", [upstream_cut] { return upstream_cut; })
        .Define("mc_p_diff_cut", [mc_p_diff_cut] { return mc_p_diff_cut; })
        .Define("goodmomres_cut", [goodmomres_cut] { return goodmomres_cut; })
        .Define("requested_trkpid", [track_pid] { return track_pid; })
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
               const ROOT::VecOps::RVec<Bool_t>& trk_opainter) -> std::vector<mu2e::TrackEvent> {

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
             "trkcalohit.edep", "trkcalohit.dt","trkmc.nstup","trkmc.nstdown","trkmc.nipaup","trkmc.nipadown","trk.nstup","trk.nstdown","trk.nipaup","trk.nipadown","trk.opainter",
	    })
        .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool { return tracksEvent.size() > 0; },
                {"tracksEvent"}, {"passEntrance_And_EMinusFit"})
    );

    /*
    // Print progress per many events
    df_event->Foreach([](int event_number) {
        if (event_number % 100000 == 0) std::cout << "Processing event: " << event_number << std::endl;
    }, {"event_number"});
    */

    std::cout << "B" << std::endl;
    // Determine total events for progress reporting. This triggers a Count() action.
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
    
    // Shared atomic to store the last printed percentage milestone to avoid duplicate prints across threads


    /*
    auto last_print_pct = std::make_shared<std::atomic<int>>( -1 );

    // A printout statement changed to print percentage every 10% (only once per 10% milestone).
    df_event->Foreach([total_events, last_print_pct](int event_number){
        if (total_events > 0) {
            int pct = static_cast<int>((100ULL * static_cast<uint64_t>(event_number)) / total_events);
            if (pct % 10 == 0) {
                int prev = last_print_pct->load(std::memory_order_relaxed);
                if (pct != prev) {
                    // Attempt to claim this percentage for printing
                    if (last_print_pct->compare_exchange_strong(prev, pct, std::memory_order_relaxed)) {
                        std::cout << "Processing: " << pct << "% (" << event_number << " / " << total_events << ")\n";
                    }
                }
            }
        } else {
            // Fallback: original periodic print if we couldn't determine total_events
            if (event_number % 100000 == 0) {
                std::cout << "Processing event: " << event_number << std::endl;
            }
        }
    }, {"event_number"});
    */


    /*
    std::atomic<int> eventCounter(0);
#pragma omp parallel for
    for (int i = 0; i < total_events; i++) {
      int event_number = ++eventCounter;
      if (event_number % 100'000 == 0) {
        std::cout << "Processed " << event_number << "/" << total_events << " events...\n";
      }
    }
    */

    std::atomic<int> eventCounter(0);
    int progressPercentage = 5; // Update every 5% of events.
#pragma omp parallel for
    for (int i = 0; i < total_events; i++) {
      int current = ++eventCounter;
      if (current % (total_events / 100 * progressPercentage) == 0) {
        std::cout << "Processed " << (100 * current / total_events) << "% of events...\n";
      }
}
    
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
						     .Define("vetoed_coincs_standard",[](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)->std::vector<mu2e::CrvHitInfoReco> {
							 return vetoed_coincidences_standard(crvcoincs,trkfit_time); },{"crvcoincs","trkfit_time"})
						     .Define("vetoed_coincs_sector",[](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)->std::vector<mu2e::CrvHitInfoReco> {
                                                         return vetoed_coincidences_sector(crvcoincs,trkfit_time); },{"crvcoincs","trkfit_time"})
							 
						     .Define("min_dT",[](mu2e::TrackEvent trackEvent0, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)-> float { 

							   if (crvcoincs.size() == 0)
							     return -9999;
							   else
							     return set_crv_min_dT(trackEvent0, crvcoincs, trkfit_time);
						     },{"trackEvent0","crvcoincs","trkfit_time"})
						     .Define("absolute_min_dT",[](mu2e::TrackEvent trackEvent0, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)-> float {

                                                           if (crvcoincs.size() == 0)
                                                             return -9999;
                                                           else
                                                             return set_crv_absolute_min_dT(trackEvent0, crvcoincs, trkfit_time);
                                                     },{"trackEvent0","crvcoincs","trkfit_time"})
.Define("trigger_crvcoinc",[](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)-> mu2e::CrvHitInfoReco {
                                                       mu2e::CrvHitInfoReco test = {};
                                                       if (crvcoincs.size() == 0)
                                                         return test;
                                                       else
                                                         return find_trigger_crvcoinc(crvcoincs,trkfit_time); }, {"crvcoincs","trkfit_time"})
						     
        .Define("sector_number", [](int sector_number)->int { return sector_number; }, {"crvsummarymc.sectorNumber"})
        .Define("cosmic_mom", [](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_sim_pdg_parent_mom(); }, {"trackEvent0"})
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
						     );

    // N-1 filter nodes (preserving logic)
    df_Nmin1_trkqual = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
        .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
                   float t0err, float t0err_cut, int nactive, float nactive_cut, float d0, float d0_cut, float tandip,
                   float tandip_min_cut, float tandip_max_cut, float lh_maxr, float lh_maxr_min_cut, float lh_maxr_max_cut,
                   const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,
                   float trkfit_mom_R, float cut_ext_mom) -> bool {

            bool passFirst = (trkfit_time > demfit_t0_min_cut) && (trkfit_time < demfit_t0_max_cut) &&
                             (t0err < t0err_cut) && (nactive > nactive_cut) && (d0 < d0_cut) &&
                             (tandip > tandip_min_cut && tandip < tandip_max_cut) &&
                             (lh_maxr > lh_maxr_min_cut && lh_maxr < lh_maxr_max_cut);
            bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
            return passFirst && passMom;
        },
        {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
         "nactive", "nactive_cut", "lh_d0", "d0_cut", "lh_tandip", "tandip_min_cut", "tandip_max_cut", "lh_maxr",
         "lh_maxr_min_cut", "lh_maxr_max_cut", "crvcoincs", "tracksEvent_pass_trkpid", "crvTimeCut", "trkfit_mom_R", "ext_mom_cut"})
    );

    // The rest of the N-1 and selection nodes are preserved with minimal changes for readability
    df_Nmin1_t0 = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
        .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
                   float t0err, float t0err_cut, int nactive, float nactive_cut, float d0, float d0_cut, float tandip,
                   float tandip_min_cut, float tandip_max_cut, float lh_maxr, float lh_maxr_min_cut, float lh_maxr_max_cut,
                   const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,
                   float trkfit_mom_R, float cut_ext_mom) -> bool {

            bool passFirst = (trkquality > trkqual_cut) && (trkfit_time < demfit_t0_max_cut) &&
                             (t0err < t0err_cut) && (nactive > nactive_cut) && (d0 < d0_cut) &&
                             (tandip > tandip_min_cut && tandip < tandip_max_cut) &&
                             (lh_maxr > lh_maxr_min_cut && lh_maxr < lh_maxr_max_cut);
            bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
            return passFirst && passMom;
        },
        {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
         "nactive", "nactive_cut", "lh_d0", "d0_cut", "lh_tandip", "tandip_min_cut", "tandip_max_cut", "lh_maxr",
         "lh_maxr_min_cut", "lh_maxr_max_cut", "crvcoincs", "tracksEvent_pass_trkpid", "crvTimeCut", "trkfit_mom_R", "ext_mom_cut"})
    );

    df_Nmin1_t0err = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
        .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
                   float t0err, float t0err_cut, int nactive, float nactive_cut, float d0, float d0_cut, float tandip,
                   float tandip_min_cut, float tandip_max_cut, float lh_maxr, float lh_maxr_min_cut, float lh_maxr_max_cut,
                   const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,
                   float trkfit_mom_R, float cut_ext_mom) -> bool {

            bool passFirst = (trkquality > trkqual_cut) && (trkfit_time > demfit_t0_min_cut && trkfit_time < demfit_t0_max_cut) &&
                             (nactive > nactive_cut) && (d0 < d0_cut) &&
                             (tandip > tandip_min_cut && tandip < tandip_max_cut) &&
                             (lh_maxr > lh_maxr_min_cut && lh_maxr < lh_maxr_max_cut);
            bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
            return passFirst && passMom;
        },
        {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
         "nactive", "nactive_cut", "lh_d0", "d0_cut", "lh_tandip", "tandip_min_cut", "tandip_max_cut", "lh_maxr",
         "lh_maxr_min_cut", "lh_maxr_max_cut", "crvcoincs", "tracksEvent_pass_trkpid", "crvTimeCut", "trkfit_mom_R", "ext_mom_cut"})
    );

    df_Nmin1_nactive = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
        .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
                   float t0err, float t0err_cut, int nactive, float nactive_cut, float d0, float d0_cut, float tandip,
                   float tandip_min_cut, float tandip_max_cut, float lh_maxr, float lh_maxr_min_cut, float lh_maxr_max_cut,
                   const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,
                   float trkfit_mom_R, float cut_ext_mom) -> bool {

            bool passFirst = (trkquality > trkqual_cut) && (trkfit_time > demfit_t0_min_cut && trkfit_time < demfit_t0_max_cut) &&
                             (t0err < t0err_cut) && (d0 < d0_cut) &&
                             (tandip > tandip_min_cut && tandip < tandip_max_cut) &&
                             (lh_maxr > lh_maxr_min_cut && lh_maxr < lh_maxr_max_cut);
            bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
            return passFirst && passMom;
        },
        {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
         "nactive", "nactive_cut", "lh_d0", "d0_cut", "lh_tandip", "tandip_min_cut", "tandip_max_cut", "lh_maxr",
         "lh_maxr_min_cut", "lh_maxr_max_cut", "crvcoincs", "tracksEvent_pass_trkpid", "crvTimeCut", "trkfit_mom_R", "ext_mom_cut"})
    );

    df_Nmin1_d0 = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
        .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
                   float t0err, float t0err_cut, int nactive, float nactive_cut, float d0, float d0_cut, float tandip,
                   float tandip_min_cut, float tandip_max_cut, float lh_maxr, float lh_maxr_min_cut, float lh_maxr_max_cut,
                   const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,
                   float trkfit_mom_R, float cut_ext_mom) -> bool {

            bool passFirst = (trkquality > trkqual_cut) && (trkfit_time > demfit_t0_min_cut && trkfit_time < demfit_t0_max_cut) &&
                             (t0err < t0err_cut) && (nactive > nactive_cut) &&
                             (tandip > tandip_min_cut && tandip < tandip_max_cut) &&
                             (lh_maxr > lh_maxr_min_cut && lh_maxr < lh_maxr_max_cut);
            bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
            return passFirst && passMom;
        },
        {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
         "nactive", "nactive_cut", "lh_d0", "d0_cut", "lh_tandip", "tandip_min_cut", "tandip_max_cut", "lh_maxr",
         "lh_maxr_min_cut", "lh_maxr_max_cut", "crvcoincs", "tracksEvent_pass_trkpid", "crvTimeCut", "trkfit_mom_R", "ext_mom_cut"})
    );

    df_Nmin1_tandip = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
        .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
                   float t0err, float t0err_cut, int nactive, float nactive_cut, float d0, float d0_cut, float tandip,
                   float tandip_min_cut, float tandip_max_cut, float lh_maxr, float lh_maxr_min_cut, float lh_maxr_max_cut,
                   const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,
                   float trkfit_mom_R, float cut_ext_mom) -> bool {

            bool passFirst = (trkquality > trkqual_cut) && (trkfit_time > demfit_t0_min_cut && trkfit_time < demfit_t0_max_cut) &&
                             (t0err < t0err_cut) && (nactive > nactive_cut) && (d0 < d0_cut) &&
                             (lh_maxr > lh_maxr_min_cut && lh_maxr < lh_maxr_max_cut);
            bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
            return passFirst && passMom;
        },
        {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
         "nactive", "nactive_cut", "lh_d0", "d0_cut", "lh_tandip", "tandip_min_cut", "tandip_max_cut", "lh_maxr",
         "lh_maxr_min_cut", "lh_maxr_max_cut", "crvcoincs", "tracksEvent_pass_trkpid", "crvTimeCut", "trkfit_mom_R", "ext_mom_cut"})
    );

    df_Nmin1_maxr = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
        .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut,
                   float t0err, float t0err_cut, int nactive, float nactive_cut, float d0, float d0_cut, float tandip,
                   float tandip_min_cut, float tandip_max_cut, float lh_maxr, float lh_maxr_min_cut, float lh_maxr_max_cut,
                   const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,
                   float trkfit_mom_R, float cut_ext_mom) -> bool {

            bool passFirst = (trkquality > trkqual_cut) && (trkfit_time > demfit_t0_min_cut && trkfit_time < demfit_t0_max_cut) &&
                             (t0err < t0err_cut) && (nactive > nactive_cut) && (d0 < d0_cut) &&
                             (tandip > tandip_min_cut && tandip < tandip_max_cut);
            bool passMom = (cut_ext_mom < 0.5) && (trkfit_mom_R > 85 && trkfit_mom_R < 200);
            return passFirst && passMom;
        },
        {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut", "trkquality", "trkqual_cut", "t0err", "t0err_cut",
         "nactive", "nactive_cut", "lh_d0", "d0_cut", "lh_tandip", "tandip_min_cut", "tandip_max_cut", "lh_maxr",
         "lh_maxr_min_cut", "lh_maxr_max_cut", "crvcoincs", "tracksEvent_pass_trkpid", "crvTimeCut", "trkfit_mom_R", "ext_mom_cut"})
    );


    std::cout << "C" << std::endl;
    df_lh_maxr = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						    .Filter([](float trkquality, float trkqual_cut, float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float t0err, float t0err_cut, int nactive, float nactive_cut, float d0, float d0_cut, float tandip, float tandip_min_cut, float tandip_max_cut, float lh_maxr, float lh_maxr_min_cut, float lh_maxr_max_cut)->bool{
						      return (trkquality > trkqual_cut) && ((trkfit_time > demfit_t0_min_cut) && (trkfit_time < demfit_t0_max_cut)) && (t0err < t0err_cut) && (nactive > nactive_cut) && (d0 < d0_cut) && (tandip > tandip_min_cut) && (tandip < tandip_max_cut) && (lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut);},
						      {"trkquality", "trkqual_cut","trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut","t0err", "t0err_cut","nactive", "nactive_cut","lh_d0", "d0_cut","lh_tandip", "tandip_min_cut", "tandip_max_cut","lh_maxr", "lh_maxr_min_cut", "lh_maxr_max_cut"})
						    /*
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
						    .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time) -> bool {
						      if (crvcoincs.size() == 0)
                                                        return true;
                                                      else
                                                        {
							  return all_coinc_pass_crv_start_end_time_cut(crvcoincs);
                                                        }

                                                    },  
						      
						      {"crvcoincs_reco","trkfit_time"},{"pass crv start and end time cuts"})
						    */						    
						    
);

    df_lh_maxr_coinc_time_cuts = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
								    .Filter([](float trkquality, float trkqual_cut, float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float t0err, float t0err_cut, int nactive, float nactive_cut, float d0, float d0_cut, float tandip, float tandip_min_cut, float tandip_max_cut, float lh_maxr, float lh_maxr_min_cut, float lh_maxr_max_cut)->bool{
                                                      return (trkquality > trkqual_cut) && ((trkfit_time > demfit_t0_min_cut) && (trkfit_time < demfit_t0_max_cut)) && (t0err < t0err_cut) && (nactive > nactive_cut) && (d0 < d0_cut) && (tandip > tandip_min_cut) && (tandip < tandip_max_cut) && (lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut);},
                                                      {"trkquality", "trkqual_cut","trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut","t0err", "t0err_cut","nactive", "nactive_cut","lh_d0", "d0_cut","lh_tandip", "tandip_min_cut", "tandip_max_cut","lh_maxr", "lh_maxr_min_cut", "lh_maxr_max_cut"})
								    .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time) -> bool {
                                                      if (crvcoincs.size() == 0)
                                                        return true;
                                                      else
                                                        {
                                                          return all_coinc_pass_crv_start_end_time_cut(crvcoincs);
                                                        }

                                                    },
                                                      {"crvcoincs_reco","trkfit_time"},{"pass crv start and end time cuts"})
                                                               );

    df_lh_maxr_after_cuts = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
                                                    .Filter([](float trkquality, float trkqual_cut, float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float t0err, float t0err_cut, int nactive, float nactive_cut, float d0, float d0_cut, float tandip, float tandip_min_cut, float tandip_max_cut, float lh_maxr, float lh_maxr_min_cut, float lh_maxr_max_cut)->bool{
                                                      return (trkquality > trkqual_cut) && ((trkfit_time > demfit_t0_min_cut) && (trkfit_time < demfit_t0_max_cut)) && (t0err < t0err_cut) && (nactive > nactive_cut) && (d0 < d0_cut) && (tandip > tandip_min_cut) && (tandip < tandip_max_cut) && (lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut);},
                                                      {"trkquality", "trkqual_cut","trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut","t0err", "t0err_cut","nactive", "nactive_cut","lh_d0", "d0_cut","lh_tandip", "tandip_min_cut", "tandip_max_cut","lh_maxr", "lh_maxr_min_cut", "lh_maxr_max_cut"})
							       /*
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
                                                    .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time) -> bool {
                                                      if (crvcoincs.size() == 0)
                                                        return true;
                                                      else
                                                        {
                                                          return all_coinc_pass_crv_start_end_time_cut(crvcoincs);
                                                        }

                                                    },
                                                      {"crvcoincs_reco","trkfit_time"},{"pass crv start and end time cuts"})    
							       */
							       );

    
    df_all = std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
        .Filter([](float trkquality, float trkqual_cut) -> bool { return trkquality > trkqual_cut; }, {"trkquality", "trkqual_cut"}, {"pass_trkqual"})
        .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut) -> bool {
            return (trkfit_time > demfit_t0_min_cut) && (trkfit_time < demfit_t0_max_cut);
        }, {"trkfit_time", "demfit_t0_min_cut", "demfit_t0_max_cut"}, {"pass_t0"})
        .Filter([](float t0err, float t0err_cut) -> bool { return t0err < t0err_cut; }, {"t0err", "t0err_cut"}, {"pass_t0err"})
        .Filter([](int nactive, float nactive_cut) -> bool { return nactive > nactive_cut; }, {"nactive", "nactive_cut"}, {"pass_nactive"})
        .Filter([](float d0, float d0_cut) -> bool { return d0 < d0_cut; }, {"lh_d0", "d0_cut"}, {"pass_d0"})
        .Filter([](float tandip, float tandip_min_cut, float tandip_max_cut) -> bool {
            return (tandip > tandip_min_cut) && (tandip < tandip_max_cut);
        }, {"lh_tandip", "tandip_min_cut", "tandip_max_cut"}, {"pass_tandip"})
        .Filter([](float lh_maxr, float lh_maxr_min_cut, float lh_maxr_max_cut, const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool {
            return (lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut);
        }, {"lh_maxr", "lh_maxr_min_cut", "lh_maxr_max_cut", "tracksEvent_pass_trkpid"}, {"pass_maxr"})
						/*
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
						*/
						
						.Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time) -> bool {
						  if (crvcoincs.size() == 0)
						    return true;
						  else
						    {
						      mu2e::CrvHitInfoReco crvcoinc = find_trigger_crvcoinc(crvcoincs,trkfit_time);
						      return coinc_pass_crv_start_end_time_cut(crvcoinc);
						    }                                                                                                                                   },
						  {"crvcoincs_reco","trkfit_time"},{"pass crv start and end time cuts"})   
						
						.Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, mu2e::CrvHitInfoReco crvcoinc, std::vector<mu2e::CrvHitInfoMC>& crvcoincsmc, float trkfit_time) -> bool {
						  if (crvcoincs.size() == 0)
						    return true;
						  else
						    return pass_sector_crv_time_cut_standard(crvcoincs,trkfit_time);
						},{"crvcoincs_reco","trigger_crvcoinc","crvcoincs_mc","trkfit_time"},{"pass crv timing"})
						.Filter([](float trkfit_mom_R)-> bool { return (trkfit_mom_R > 85); },{"trkfit_mom_R"},{"pass widest mom"})
						.Filter([](float trkfit_mom_R)-> bool { return (trkfit_mom_R > 100 && trkfit_mom_R < 110); },{"trkfit_mom_R"},{"pass ext sig mom"})
						.Filter([](float trkfit_mom_R)-> bool { return (trkfit_mom_R > 103.6 && trkfit_mom_R < 104.9); },{"trkfit_mom_R"},{"pass signal mom"})
						
						
						);
    

    df_Nmin1_other = std::make_shared<ROOT::RDF::RNode>((*df_lh_maxr)
        .Filter([](float trkfit_mom_R, float cut_ext_mom, const std::vector<mu2e::TrackEvent>& tracksEvent) -> bool {
            if (cut_ext_mom < 0.5) {
                return trkfit_mom_R > 100 && trkfit_mom_R < 110;
            }
            return true;
        }, {"trkfit_mom_R", "ext_mom_cut", "tracksEvent_pass_trkpid"}, {})
    );

    df_pass_crv = std::make_shared<ROOT::RDF::RNode>((*df_lh_maxr)
        .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time, int crvCut) -> bool {
            bool passCRV = true;
            float t_window_low = 100;  // ns
            float t_window_high = 100; // ns

            bool considerEvent = false;
            int size = 0;

            for (const auto& crvcoinc : crvcoincs) {
                if (crvcoinc.timeStart > 450 && crvcoinc.timeStart < 1550 && crvcoinc.timeEnd < 1690) ++size;
            }
            if (size == static_cast<int>(crvcoincs.size())) considerEvent = true;

            for (const auto& crvcoinc : crvcoincs) {
                if (crvCut == 0) {
                    if (trkfit_time > crvcoinc.timeStart - t_window_low && trkfit_time < crvcoinc.timeEnd + t_window_high)
                        passCRV = false;
                } else if (crvCut == 2) {
                    if (trkfit_time - crvcoinc.time > -25 && trkfit_time - crvcoinc.time < 150) passCRV = false;
                }
            }

            return (passCRV == true && considerEvent == true);
        }, {"crvcoincs", "trkfit_time", "crvTimeCut"}, {"pass_crv"})
    );

    df_pass_momR = std::make_shared<ROOT::RDF::RNode>((*df_pass_crv)
        .Filter([](float trkfit_mom_R, float cut_ext_mom) -> bool {
            if (cut_ext_mom < 0.5) return trkfit_mom_R > 100 && trkfit_mom_R < 110;
            return true;
        }, {"trkfit_mom_R", "ext_mom_cut"}, {"pass_ext_mom"})
    );

    df_pass_signal_momR = std::make_shared<ROOT::RDF::RNode>((*df_pass_momR)
        .Filter([](float trkfit_mom_R, float cut_sig_mom) -> bool {
            if (cut_sig_mom < 0.5) return trkfit_mom_R > 103.6 && trkfit_mom_R < 104.9;
            return true;
        }, {"trkfit_mom_R", "sig_mom_cut"}, {"pass_sig_mom"})
    );

    // Constructor done
}
