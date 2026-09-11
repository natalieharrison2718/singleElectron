#include "Defines.hh"
#include <vector>
#include "TBranch.h"
#include "TH1F.h"
#include <iostream>
#include <fstream>
#include <cassert>
#include <cmath>
#include <limits>
#include <TF1.h>
#include <fstream>
#include <tbb/parallel_for.h>
#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>
#include <algorithm>
#include <map>
#include <array>

/*
std::vector<bool> compute_no_multi_trk_veto_per_track(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& track_pdg,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit,
    bool is_minus_sign_analysis,
    float dt_threshold_ns)
{
    const size_t n = trkSegsInfo.size();
    std::vector<bool> pass(n, true);

    if (!is_minus_sign_analysis) {
        return pass;
    }

    if (track_pdg.size() < n || trk_status.size() < n || track_goodfit.size() < n) {
        return pass;
    }

    std::vector<TrackDirection> dir(n, TrackDirection::Unknown);
    std::vector<float> tfront(n, std::numeric_limits<float>::quiet_NaN());
    std::vector<bool> good(n, false);
    std::vector<bool> reco_epm(n, false);
    std::vector<bool> eligible(n, false);

    for (size_t i = 0; i < n; ++i) {
        dir[i] = classify_track_direction_tt_front_earliest(trkSegsInfo[i]);
        tfront[i] = earliest_tt_front_time(trkSegsInfo[i]);
        good[i] = (trk_status[i] >= 0) && (track_goodfit[i] != 0);
        reco_epm[i] = (track_pdg[i] == 11) || (track_pdg[i] == -11);
        eligible[i] =
            good[i] &&
            reco_epm[i] &&
            (dir[i] == TrackDirection::Downstream) &&
            std::isfinite(tfront[i]);
    }

    bool any_eligible = false;
    for (bool e : eligible) {
        if (e) {
            any_eligible = true;
            break;
        }
    }
    if (!any_eligible) {
        return pass;
    }

    for (size_t i = 0; i < n; ++i) {
        if (!eligible[i]) {
            pass[i] = true;
            continue;
        }

        int n_coincident = 0;
        for (size_t j = 0; j < n; ++j) {
            if (!eligible[j]) continue;

            const float dt = std::fabs(tfront[i] - tfront[j]);
            if (dt < dt_threshold_ns) {
                ++n_coincident;
            }
        }

        const int self_count = eligible[i] ? 1 : 0;
        const bool has_other_coincident = (n_coincident - self_count) > 0;
        pass[i] = !has_other_coincident;
    }

    return pass;
}
*/



std::vector<bool> compute_upstream_veto_per_track(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit,
    float dt_min_ns,
    float dt_max_ns)
{
    const size_t n = trkSegsInfo.size();
    std::vector<bool> pass(n, true);

    if (trk_status.size() < n || track_goodfit.size() < n) {
        return pass;
    }

    std::vector<TrackDirection> dir(n, TrackDirection::Unknown);
    std::vector<float> tfront(n, std::numeric_limits<float>::quiet_NaN());
    std::vector<bool> good(n, false);
    std::vector<bool> valid_time(n, false);

    for (size_t i = 0; i < n; ++i) {
        dir[i] = classify_track_direction_tt_front_earliest(trkSegsInfo[i]);
        tfront[i] = earliest_tt_front_time(trkSegsInfo[i]);
        good[i] = (trk_status[i] >= 0) && (track_goodfit[i] != 0);
        valid_time[i] = std::isfinite(tfront[i]);
    }

    for (size_t i = 0; i < n; ++i) {
        const bool is_target =
            (dir[i] == TrackDirection::Downstream) &&
            good[i] &&
            valid_time[i];

        if (!is_target) {
            pass[i] = true;
            continue;
        }

        bool has_bad_partner = false;
        for (size_t j = 0; j < n; ++j) {
            if (j == i) continue;

            const bool is_partner =
                (dir[j] == TrackDirection::Upstream) &&
                good[j] &&
                valid_time[j];

            if (!is_partner) continue;

            const float dt = tfront[i] - tfront[j];
            if (dt >= dt_min_ns && dt <= dt_max_ns) {
                has_bad_partner = true;
                break;
            }
        }

        pass[i] = !has_bad_partner;
    }

    return pass;
}

std::vector<mu2e::TrackEvent> makeTruthTrackEvent(
    const std::vector<std::vector<mu2e::SimInfo>>& trkmcsim,
    const std::vector<std::vector<mu2e::SurfaceStepInfo>>& trksegsmc,
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const std::vector<std::vector<mu2e::LoopHelixInfo>>& loopHelixInfo,
    const ROOT::VecOps::RVec<Int_t>& nhits,
    const ROOT::VecOps::RVec<Int_t>& nactive,
    const ROOT::VecOps::RVec<Float_t>& trkqual,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    int event_num,
    int /*event_run*/,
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
    const ROOT::VecOps::RVec<Bool_t>& trk_opainter
                                             )
{
    gErrorIgnoreLevel = kError;

    std::vector<mu2e::TrackEvent> trackEvents;

    // Early returns - check sizes first                                                                                                              
    if (!(trkmcsim.size() == trkSegsInfo.size() &&
          trkmcsim.size() == loopHelixInfo.size() &&
          trkmcsim.size() == trksegsmc.size()))
      {
	std::cout << "event mismatch. event num = " << event_num << "\tevent subrun = " << event_subrun << std::endl;
      }
      return trackEvents;

    // Count e- tracks (single-threaded, very fast)

    /*
    int num_eminus_track = 0;
    for (size_t i = 0; i < track_pdg.size(); ++i) {
        if (track_pdg[i] == 11 && trkqual[i] > 0.1f)
            ++num_eminus_track;
    }
    */

    // Upstream-veto mask (Python-equivalent, per track)
    const auto upstream_veto_pass = compute_upstream_veto_per_track(trkSegsInfo, trk_status, track_goodfit, 40.0f, 110.0f);

    const bool is_minus_sign_analysis = true; // align with python minus-mode multitrack veto
    const auto no_multi_trk_veto_pass = compute_no_multi_trk_veto_per_track(trkSegsInfo, track_pdg, trk_status, track_goodfit, is_minus_sign_analysis, 150.0f);

    
    tbb::enumerable_thread_specific<std::vector<mu2e::TrackEvent>> threadLocal;
    std::atomic<bool> is_upstream{false};

    // OPTIMIZED: Single parallel pass - check upstream AND build events                                                                              
    tbb::parallel_for(tbb::blocked_range<size_t>(0, trkSegsInfo.size()),
        [&](const tbb::blocked_range<size_t>& r) {
            auto& threadEvents = threadLocal.local();
            threadEvents.reserve(2); // Most events have 1-2 tracks                                                                                   

            for (size_t track = r.begin(); track < r.end(); ++track) {
	      //if (track_pdg[track] != 11) continue;

                const auto& trkSegInfo = trkSegsInfo[track];
                const auto& loopHelicies = loopHelixInfo[track];
                const auto& trksegmc = trksegsmc[track];

		// Safety check early                                                                                                                
                if (track >= calo_dt.size() || track >= calo_edep.size() ||
                    track >= nhits.size() || track >= track_fitcon.size() ||
                    track >= track_nmatactive.size() || track >= track_nnullambig.size()) {
                    DEBUG("Vector size mismatch");
                    continue;
                }

                mu2e::TrackEvent trackEvent;

		trackEvent.set_track_pdg(track_pdg[track]);
                // Check upstream while building event (single loop)                                                                                 // new (Python-compatible downstream)

		const TrackDirection dir = classify_track_direction_tt_front_earliest(trkSegInfo);
		const bool track_is_downstream = (dir == TrackDirection::Downstream);
		const bool track_is_upstream   = (dir == TrackDirection::Upstream);
		const bool track_is_unknown    = (dir == TrackDirection::Unknown);
		
		if (track_is_upstream) {
		  is_upstream.store(true, std::memory_order_relaxed);
		}

		// Process MC segments (unrolled small loop)                                                                                         
                for (const auto& mc : trksegmc) {
                    if (mc.sid == 0) {
                        trackEvent.set_mc_mom_entrance(mc.mom.R());
                    } else if (mc.sid == 2) {
                        trackEvent.set_mc_mom_exit(mc.mom.R());
                    }
                }

                // Find parent info ONCE per track (expensive operation)                                                                             
                const mu2e::SimInfo& parent = findPrimaryParent(trkmcsim[track]);
                const mu2e::SimInfo& trackParent = findTrackParent(trkmcsim[track], false);
                const int trkpid = trackParent.pdg;                                                                                                


                // Find required segments - single loop with early collection                                                                        
                float t1 = -999.0f;
                float t0err = 99999999999999.0f;
                bool found_sid_0 = false;

		for (size_t seg_num = 0; seg_num < trkSegInfo.size(); ++seg_num) {
                    const auto& trkSeg = trkSegInfo[seg_num];
                    const auto& loopHelix = loopHelicies[seg_num];

                    if (trkSeg.sid >= 0 && trkSeg.sid < 3) {
                        if (trkSeg.sid == 1) {
                            t0err = loopHelix.t0err;
                            trackEvent.set_hit_count(nhits[track]);
                            trackEvent.set_trk_mom_center(trkSeg.mom.R());
                            t1 = trkSeg.time;
                        } else if (trkSeg.sid == 2) {
                            trackEvent.set_trk_mom_exit(trkSeg.mom.R());
                        } else if (trkSeg.sid == 0 && !found_sid_0) {
                            // Process sid==0 inline to avoid second loop                                                                            
                            found_sid_0 = true;
			    if (found_sid_0 == true)
			      trackEvent.set_pass_entrance(2);
			    else
			      trackEvent.set_pass_entrance(-1);
			
                            // Set upstream using local variable (no atomic read)                                                                    

			    // Match analyze.py semantics:
			    // downstream if any(~in_trk || pz>0), upstream if any(TT_Mid && pz<0)
			    // Encode as: downstream=0, upstream=-1, else unknown=-2
			    trackEvent.set_upstream(track_is_downstream ? 0 : (track_is_upstream ? -1 : -2));

			    
			    if (track < no_multi_trk_veto_pass.size())
			      trackEvent.set_no_multi_trk_veto(no_multi_trk_veto_pass[track] ? 1 : 0);
			    if (track < upstream_veto_pass.size())
			      trackEvent.set_upstream_veto(upstream_veto_pass[track] ? 1 : 0);
                            // Populate all fields efficiently                                                                                       
                            trackEvent.set_calo_dt(calo_dt[track]);
                            trackEvent.set_calo_E(calo_edep[track]);
                            trackEvent.set_trk_status(trk_status[track]);
                            trackEvent.set_trkpid(trkpid);
                            trackEvent.set_sector_number(sectorNumber);
                            trackEvent.set_event_num(event_num);
                            trackEvent.set_event_subrun(event_subrun);
                            trackEvent.set_trkqual(trkqual[track]);
                            trackEvent.set_trk_nmatactive0(track_nmatactive[track]);
                            trackEvent.set_trk_fitcon(track_fitcon[track]);

			    trackEvent.set_sim_matched_hits(trackParent.nhits);
                            trackEvent.set_sim_active_matched_hits(trackParent.nactive);
                            trackEvent.set_sim_rank(trackParent.rank);
                            trackEvent.set_sim_pdg_parent(parent.pdg);
                            trackEvent.set_sim_pdg_parent_mom(parent.mom.R());
                            trackEvent.set_sim_pdg_child(trackParent.pdg);
                            trackEvent.set_sim_startCode(trackParent.startCode);
                            trackEvent.set_sim_stopCode(trackParent.stopCode);
                            trackEvent.set_sim_gen(trackParent.gen);

                            trackEvent.set_sim_parent_x(parent.pos.X());
                            trackEvent.set_sim_parent_y(parent.pos.Y());
                            trackEvent.set_sim_parent_z(parent.pos.Z());
                            trackEvent.set_nactive0(nactive[track]);
                            trackEvent.set_trk_nnullambig0(track_nnullambig[track]);
                            trackEvent.set_nhits0(nhits[track]);
                            trackEvent.set_trk_mom_entrance(trkSeg.mom.R());
                            trackEvent.set_trkfit_mom(trkSeg.mom);
                            trackEvent.set_trkfit_pos(trkSeg.pos);
			    trackEvent.set_trkfit_entrance_x(trkSeg.pos.X());
                            trackEvent.set_trkfit_entrance_y(trkSeg.pos.Y());
                            trackEvent.set_trkfit_entrance_z(trkSeg.pos.Z());
                            trackEvent.set_trkfit_time(t1);
                            trackEvent.set_trkfit_momerr(trkSeg.momerr);

                            trackEvent.set_loophelix_maxr(loopHelix.maxr);
                            trackEvent.set_loophelix_rad(loopHelix.rad);
                            trackEvent.set_loophelix_lam(loopHelix.lam);
                            trackEvent.set_loophelix_cx(loopHelix.cx);
                            trackEvent.set_loophelix_cy(loopHelix.cy);
                            trackEvent.set_loophelix_phi0(loopHelix.phi0);
                            trackEvent.set_loophelix_t0(loopHelix.t0);
                            trackEvent.set_t0err(t0err);
                            trackEvent.set_loophelix_d0(loopHelix.d0);

                            // OPTIMIZED: Use std::hypot (faster and more accurate than sqrt(x*x + y*y))                                             
                            const float xy_norm = std::hypot(trkSeg.mom.X(), trkSeg.mom.Y());
                            trackEvent.set_loophelix_tanDip(trkSeg.mom.Z() / xy_norm);

                            trackEvent.set_loophelix_raderr(loopHelix.raderr);
                            trackEvent.set_loophelix_lamerr(loopHelix.lamerr);
                            trackEvent.set_loophelix_cxerr(loopHelix.cxerr);
                            trackEvent.set_loophelix_cyerr(loopHelix.cyerr);
                            trackEvent.set_loophelix_phi0err(loopHelix.phi0err);
    

			    // Safe vector access with size checks                                                                                   
                            if (track < trkmc_nstup.size()) trackEvent.set_trkmc_nstup(trkmc_nstup[track]);
                            if (track < trkmc_nstdown.size()) trackEvent.set_trkmc_nstdown(trkmc_nstdown[track]);
                            if (track < trkmc_nipaup.size()) trackEvent.set_trkmc_nipaup(trkmc_nipaup[track]);
                            if (track < trkmc_nipadown.size()) trackEvent.set_trkmc_nipadown(trkmc_nipadown[track]);
                            if (track < trk_nstup.size()) trackEvent.set_trk_nstup(trk_nstup[track]);
                            if (track < trk_nstdown.size()) trackEvent.set_trk_nstdown(trk_nstdown[track]);
                            if (track < trk_nipaup.size()) trackEvent.set_trk_nipaup(trk_nipaup[track]);
                            if (track < trk_nipadown.size()) trackEvent.set_trk_nipadown(trk_nipadown[track]);
                            if (track < trk_opainter.size()) trackEvent.set_trk_opainter(trk_opainter[track] ? -2 : 0);
                        }
                    }
                }

                // Only add if we found sid==0                                                                                                       
                //if (found_sid_0) {
		threadEvents.emplace_back(std::move(trackEvent));
		    //}
            
	    
	    }
	});
    
    // OPTIMIZED: Combine results with move semantics                                                                                                
    size_t total_size = 0;
    for (const auto& local : threadLocal)
      total_size += local.size();

    trackEvents.reserve(total_size);
    for (auto& local : threadLocal) {
        trackEvents.insert(trackEvents.end(),
                          std::make_move_iterator(local.begin()),
                          std::make_move_iterator(local.end()));
    }

    return trackEvents;
}

			    
std::vector<mu2e::TrackEvent> makeTrackEvent(
    const std::vector<std::vector<mu2e::SimInfo>>& trkmcsim,
    const std::vector<std::vector<mu2e::SurfaceStepInfo>>& trksegsmc,
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const std::vector<std::vector<mu2e::LoopHelixInfo>>& loopHelixInfo,
    const ROOT::VecOps::RVec<Int_t>& nhits,
    const ROOT::VecOps::RVec<Int_t>& nactive,
    const ROOT::VecOps::RVec<Float_t>& trkqual,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    int event_num,
    int /*event_run*/,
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
    const ROOT::VecOps::RVec<Bool_t>& trk_opainter,
    const ROOT::VecOps::RVec<Float_t>& trkpid
					     )


{
    gErrorIgnoreLevel = kError;

    std::vector<mu2e::TrackEvent> trackEvents;
    
    // Early returns - check sizes first
    if (!(trkmcsim.size() == trkSegsInfo.size() && 
          trkmcsim.size() == loopHelixInfo.size() && 
          trkmcsim.size() == trksegsmc.size()
	  ))
      {
	std::cout << "size mismatch. event = " << event_num << "\t, subrun = " << event_subrun << std::endl;
	std::cout << "trkmcsim.size() = " << trkmcsim.size() << std::endl;
	std::cout << "trkSegsInfo.size() = " << trkSegsInfo.size() << std::endl;
	std::cout << "loopHelixInfo.size() = " << loopHelixInfo.size() << std::endl;
	std::cout << "trksegmc.size() = " << trksegsmc.size() << std::endl;
        return trackEvents;
      }

    // Count e- tracks (single-threaded, very fast)
    int num_eminus_track = 0;
    for (size_t i = 0; i < track_pdg.size(); ++i) {
        if (track_pdg[i] == 11 && trkqual[i] > 0.1f)
            ++num_eminus_track;
    }


    // Upstream-veto mask (Python-equivalent, per track)
    const auto upstream_veto_pass = compute_upstream_veto_per_track(trkSegsInfo, trk_status, track_goodfit, 40.0f, 110.0f);

    const bool is_minus_sign_analysis = true; // align with python minus-mode multitrack veto
    const auto no_multi_trk_veto_pass = compute_no_multi_trk_veto_per_track(trkSegsInfo, track_pdg, trk_status, track_goodfit, is_minus_sign_analysis, 150.0f);
    
    tbb::enumerable_thread_specific<std::vector<mu2e::TrackEvent>> threadLocal;
    std::atomic<bool> is_upstream{false};

    // OPTIMIZED: Single parallel pass - check upstream AND build events
    tbb::parallel_for(tbb::blocked_range<size_t>(0, trkSegsInfo.size()),
        [&](const tbb::blocked_range<size_t>& r) {
            auto& threadEvents = threadLocal.local();
            threadEvents.reserve(2); // Most events have 1-2 tracks
            
            for (size_t track = r.begin(); track < r.end(); ++track) {
	      //if (track_pdg[track] != 11) continue;

                const auto& trkSegInfo = trkSegsInfo[track];
                const auto& loopHelicies = loopHelixInfo[track];
                const auto& trksegmc = trksegsmc[track];

                // Safety check early
                if (track >= calo_dt.size() || track >= calo_edep.size() || 
                    track >= nhits.size() || track >= track_fitcon.size() ||
                    track >= track_nmatactive.size() || track >= track_nnullambig.size()) {
                    DEBUG("Vector size mismatch");
                    continue;
                }

                mu2e::TrackEvent trackEvent;
		trackEvent.set_track_pdg(track_pdg[track]);
                // Check upstream while building event (single loop)
		// Check direction while building event (single loop)

		const TrackDirection dir = classify_track_direction_tt_front_earliest(trkSegInfo);
		const bool track_is_downstream = (dir == TrackDirection::Downstream);
		const bool track_is_upstream   = (dir == TrackDirection::Upstream);
		const bool track_is_unknown    = (dir == TrackDirection::Unknown);
		
 
		if (track_is_upstream) {
		  is_upstream.store(true, std::memory_order_relaxed);
		}

                // Process MC segments (unrolled small loop)
                for (const auto& mc : trksegmc) {
                    if (mc.sid == 0) {
                        trackEvent.set_mc_mom_entrance(mc.mom.R());
                    } else if (mc.sid == 2) {
                        trackEvent.set_mc_mom_exit(mc.mom.R());
                    }
                }

                // Find parent info ONCE per track (expensive operation)
                const mu2e::SimInfo& parent = findPrimaryParent(trkmcsim[track]);
                const mu2e::SimInfo& trackParent = findTrackParent(trkmcsim[track], false);
                //const int trkpid = trackParent.pdg;

		
                // Find required segments - single loop with early collection
                float t1 = -999.0f;
                float t0err = 99999999999999.0f;
                bool found_sid_0 = false;
                
                for (size_t seg_num = 0; seg_num < trkSegInfo.size(); ++seg_num) {
                    const auto& trkSeg = trkSegInfo[seg_num];
                    const auto& loopHelix = loopHelicies[seg_num];

                    if (trkSeg.sid >= 0 && trkSeg.sid < 3) {
                        if (trkSeg.sid == 1) {
                            t0err = loopHelix.t0err;
                            trackEvent.set_hit_count(nhits[track]);
                            trackEvent.set_trk_mom_center(trkSeg.mom.R());
                            t1 = trkSeg.time;
                        } else if (trkSeg.sid == 2) {
                            trackEvent.set_trk_mom_exit(trkSeg.mom.R());
                        } else if (trkSeg.sid == 0 && !found_sid_0) {
                            // Process sid==0 inline to avoid second loop
                            found_sid_0 = true;

			    if (found_sid_0==true)
			      trackEvent.set_pass_entrance(2);
			    else
			      trackEvent.set_pass_entrance(-1);

			  
                            // Set upstream using local variable (no atomic read)

			    // Match analyze.py semantics:
			    // downstream if any(~in_trk || pz>0), upstream if any(TT_Mid && pz<0)
			    // Encode as: downstream=0, upstream=-1, else unknown=-2
			    trackEvent.set_upstream(track_is_downstream ? 0 : (track_is_upstream ? -1 : -2));

			    if (track < no_multi_trk_veto_pass.size())
			      trackEvent.set_no_multi_trk_veto(no_multi_trk_veto_pass[track] ? 1 : 0);
			    
			    if (track < upstream_veto_pass.size())
			      trackEvent.set_upstream_veto(upstream_veto_pass[track] ? 1 : 0); 
			    
                            // Populate all fields efficiently
                            trackEvent.set_calo_dt(calo_dt[track]);
                            trackEvent.set_calo_E(calo_edep[track]);
                            trackEvent.set_trk_status(trk_status[track]);
                            trackEvent.set_trkpid_score(trkpid[track]);
                            trackEvent.set_sector_number(sectorNumber);
                            trackEvent.set_event_num(event_num);
                            trackEvent.set_event_subrun(event_subrun);
                            trackEvent.set_trkqual(trkqual[track]);
                            trackEvent.set_trk_nmatactive0(track_nmatactive[track]);
                            trackEvent.set_trk_fitcon(track_fitcon[track]);
                            
                            trackEvent.set_sim_matched_hits(trackParent.nhits);
                            trackEvent.set_sim_active_matched_hits(trackParent.nactive);
                            trackEvent.set_sim_rank(trackParent.rank);
                            trackEvent.set_sim_pdg_parent(parent.pdg);
                            trackEvent.set_sim_pdg_parent_mom(parent.mom.R());
                            trackEvent.set_sim_pdg_child(trackParent.pdg);
                            trackEvent.set_sim_startCode(trackParent.startCode);
                            trackEvent.set_sim_stopCode(trackParent.stopCode);
                            trackEvent.set_sim_gen(trackParent.gen);
                            
                            trackEvent.set_sim_parent_x(parent.pos.X());
                            trackEvent.set_sim_parent_y(parent.pos.Y());
                            trackEvent.set_sim_parent_z(parent.pos.Z());
                            trackEvent.set_nactive0(nactive[track]);
                            trackEvent.set_trk_nnullambig0(track_nnullambig[track]);
                            trackEvent.set_nhits0(nhits[track]);
                            trackEvent.set_trk_mom_entrance(trkSeg.mom.R());
                            trackEvent.set_trkfit_mom(trkSeg.mom);
                            trackEvent.set_trkfit_pos(trkSeg.pos);
                            trackEvent.set_trkfit_entrance_x(trkSeg.pos.X());
                            trackEvent.set_trkfit_entrance_y(trkSeg.pos.Y());
                            trackEvent.set_trkfit_entrance_z(trkSeg.pos.Z());
                            trackEvent.set_trkfit_time(t1);
                            trackEvent.set_trkfit_momerr(trkSeg.momerr);
                            
                            trackEvent.set_loophelix_maxr(loopHelix.maxr);
                            trackEvent.set_loophelix_rad(loopHelix.rad);
                            trackEvent.set_loophelix_lam(loopHelix.lam);
                            trackEvent.set_loophelix_cx(loopHelix.cx);
                            trackEvent.set_loophelix_cy(loopHelix.cy);
                            trackEvent.set_loophelix_phi0(loopHelix.phi0);
                            trackEvent.set_loophelix_t0(loopHelix.t0);
                            trackEvent.set_t0err(t0err);
                            trackEvent.set_loophelix_d0(loopHelix.d0);
                            
                            // OPTIMIZED: Use std::hypot (faster and more accurate than sqrt(x*x + y*y))
                            const float xy_norm = std::hypot(trkSeg.mom.X(), trkSeg.mom.Y());
                            trackEvent.set_loophelix_tanDip(trkSeg.mom.Z() / xy_norm);
                            
                            trackEvent.set_loophelix_raderr(loopHelix.raderr);
                            trackEvent.set_loophelix_lamerr(loopHelix.lamerr);
                            trackEvent.set_loophelix_cxerr(loopHelix.cxerr);
                            trackEvent.set_loophelix_cyerr(loopHelix.cyerr);
                            trackEvent.set_loophelix_phi0err(loopHelix.phi0err);
                            
                            // Safe vector access with size checks
                            if (track < trkmc_nstup.size()) trackEvent.set_trkmc_nstup(trkmc_nstup[track]);
                            if (track < trkmc_nstdown.size()) trackEvent.set_trkmc_nstdown(trkmc_nstdown[track]);
                            if (track < trkmc_nipaup.size()) trackEvent.set_trkmc_nipaup(trkmc_nipaup[track]);
                            if (track < trkmc_nipadown.size()) trackEvent.set_trkmc_nipadown(trkmc_nipadown[track]);
                            if (track < trk_nstup.size()) trackEvent.set_trk_nstup(trk_nstup[track]);
                            if (track < trk_nstdown.size()) trackEvent.set_trk_nstdown(trk_nstdown[track]);
                            if (track < trk_nipaup.size()) trackEvent.set_trk_nipaup(trk_nipaup[track]);
                            if (track < trk_nipadown.size()) trackEvent.set_trk_nipadown(trk_nipadown[track]);
                            if (track < trk_opainter.size()) trackEvent.set_trk_opainter(trk_opainter[track] ? -2 : 0);
                        }
                    }
                }
		
                // Only add if we found sid==0
                //if (found_sid_0) {
		threadEvents.emplace_back(std::move(trackEvent));
		  //}
            }
        });
    
    // OPTIMIZED: Combine results with move semantics
    size_t total_size = 0;
    for (const auto& local : threadLocal)
      total_size += local.size();
    
    trackEvents.reserve(total_size);
    for (auto& local : threadLocal) {
      trackEvents.insert(trackEvents.end(), 
			 std::make_move_iterator(local.begin()),
			 std::make_move_iterator(local.end()));
    }
    
    return trackEvents;
}

// OPTIMIZED CRV functions using std::fabs instead of TMath::Abs
mu2e::CrvHitInfoReco find_trigger_crvcoinc(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)
{
    return *std::min_element(crvcoincs.begin(), crvcoincs.end(),
        [trkfit_time](const mu2e::CrvHitInfoReco& a, const mu2e::CrvHitInfoReco& b) {
            return std::fabs((trkfit_time - a.time) - 48.2f) < 
                   std::fabs((trkfit_time - b.time) - 48.2f);
        });
}

mu2e::CrvHitInfoReco min_dT_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)
{
    return *std::min_element(crvcoincs.begin(), crvcoincs.end(),
        [trkfit_time](const mu2e::CrvHitInfoReco& a, const mu2e::CrvHitInfoReco& b) {
            return std::fabs(trkfit_time - a.time) < std::fabs(trkfit_time - b.time);
        });
}

mu2e::CrvHitInfoReco trigger_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)
{
    return *std::min_element(crvcoincs.begin(), crvcoincs.end(),
        [trkfit_time](const mu2e::CrvHitInfoReco& a, const mu2e::CrvHitInfoReco& b) {
            return std::fabs(trkfit_time - a.time - 48.2f) < 
                   std::fabs(trkfit_time - b.time - 48.2f);
        });
}

mu2e::CrvHitInfoReco ymax_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs)
{
    return *std::max_element(crvcoincs.begin(), crvcoincs.end(),
        [](const mu2e::CrvHitInfoReco& a, const mu2e::CrvHitInfoReco& b) {
            return a.pos.Y() < b.pos.Y();
        });
}

float findCRVPEThresholdCompare(const mu2e::CrvHitInfoReco& crvcoinc)
{
    float PEsInSide0[4];
    float PEsInSide1[4];
    
    // OPTIMIZED: Unrolled loop (only 4 iterations)
    for (int i = 0; i < 4; ++i) {
        const int idx = i * mu2e::CRVId::nSidesPerBar;
        PEsInSide0[i] = crvcoinc.sidePEsPerLayer[idx];
        PEsInSide1[i] = crvcoinc.sidePEsPerLayer[idx + 1];
    }
    
    // OPTIMIZED: Partial sort to get 2nd element (O(n) vs O(n log n))
    std::nth_element(PEsInSide0, PEsInSide0 + 1, PEsInSide0 + 4);
    std::nth_element(PEsInSide1, PEsInSide1 + 1, PEsInSide1 + 4);
    
    const int sectorType = crvcoinc.sectorType;
    
    if (sectorType == 1 || sectorType == 2 || sectorType == 9) {
        return std::max(PEsInSide0[1], PEsInSide1[1]);
    } else if (sectorType == 3) {
        const float z = crvcoinc.pos.Z();
        if (z > -12351.1f && z < -9867.1f) {
            return std::max(PEsInSide0[0], PEsInSide1[0]);
        } else {
            return std::max(PEsInSide0[1], PEsInSide1[1]);
        }
    } else {
        return std::max(PEsInSide0[0], PEsInSide1[0]);
    }
}

void printPEsPerLayer(const mu2e::CrvHitInfoReco& crvcoinc)
{

  float PEsInSide0[4];
    float PEsInSide1[4];

    // OPTIMIZED: Unrolled loop (only 4 iterations)                                                                                           
    for (int i = 0; i < 4; ++i) {
        const int idx = i * mu2e::CRVId::nSidesPerBar;
        PEsInSide0[i] = crvcoinc.sidePEsPerLayer[idx];
	PEsInSide1[i] = crvcoinc.sidePEsPerLayer[idx + 1];
    }

    // OPTIMIZED: Partial sort to get 2nd element (O(n) vs O(n log n))                                                                        
    std::nth_element(PEsInSide0, PEsInSide0 + 1, PEsInSide0 + 4);
    std::nth_element(PEsInSide1, PEsInSide1 + 1, PEsInSide1 + 4);

    std::cout << "PEsPerLayerSide0 = [ " << PEsInSide0[0] << ", " << PEsInSide0[1] << ", " << PEsInSide0[2] << ", " << PEsInSide0[3] << "]" << std::endl;
    std::cout << "PEsPerLayerSide1 = [ " << PEsInSide1[0] << ", " << PEsInSide1[1] << ", " << PEsInSide1[2] << ", " << PEsInSide1[3] <<	"]" << std::endl;

    return;
}
    
float set_crv_min_dT(mu2e::TrackEvent& trackEvent0, 
                     const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, 
                     float trkfit_time)
{
    if (crvcoincs.empty()) return -999.0f;

    auto min_it = std::min_element(crvcoincs.begin(), crvcoincs.end(),
        [trkfit_time](const mu2e::CrvHitInfoReco& a, const mu2e::CrvHitInfoReco& b) {
            return std::fabs((trkfit_time - a.time) - 48.2f) < 
                   std::fabs((trkfit_time - b.time) - 48.2f);
        });

    const float min_dT = trkfit_time - min_it->time;
    trackEvent0.set_min_dT(min_dT);
    return min_dT;
}

float set_crv_absolute_min_dT(mu2e::TrackEvent& trackEvent0, 
                               const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, 
                               float trkfit_time)
{
    if (crvcoincs.empty()) return -999.0f;

    auto min_it = std::min_element(crvcoincs.begin(), crvcoincs.end(),
        [trkfit_time](const mu2e::CrvHitInfoReco& a, const mu2e::CrvHitInfoReco& b) {
            return std::fabs(trkfit_time - a.time) < std::fabs(trkfit_time - b.time);
        });

    const float min_dT = trkfit_time - min_it->time;
    trackEvent0.set_absolute_min_dT(min_dT);
    return min_dT;
}

std::map<std::array<float, 4>, std::array<float, 4>> find_PEsPerLayer(mu2e::CrvHitInfoReco crvcoinc)
{
  std::map<std::array<float, 4>, std::array<float, 4>> PEsInSides;

  std::array<float, 4> PEsInSide0 = {0,0,0,0};
  std::array<float, 4> PEsInSide1 = {0,0,0,0};

  for (int i_side = 0; i_side < mu2e::CRVId::nSidesPerBar; i_side++)
    {
      for (int i_layer = 0; i_layer < mu2e::CRVId::nLayers; i_layer++)
        {
          // Calculate layer/side index
          int layerSideIndex = i_layer * mu2e::CRVId::nSidesPerBar + i_side;
          // Get sidePEsPerLayer
          float sidePEsPerLayer = crvcoinc.sidePEsPerLayer[layerSideIndex];

          if(i_side == 0)
            PEsInSide0[i_layer] = sidePEsPerLayer;
          else
            PEsInSide1[i_layer] = sidePEsPerLayer;
        }
    }

  // Insert once, after both arrays are fully populated
  PEsInSides.insert(std::make_pair(PEsInSide0, PEsInSide1));

  return PEsInSides;
}
  
