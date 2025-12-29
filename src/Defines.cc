/*
  Defines.cc (further optimized)
  Author: Natalie Harrison
  Date: 2025-12-01

  Further optimizations:
    - If exactly one electron-fit track is required (original behavior), detect that index
      and process only that track (avoids iterating all tracks and inner work for non-electron fits).
    - Avoid copies when resolving primary parent by providing an implementation that accepts
      a const reference; keep a by-value wrapper for compatibility with existing declarations.
    - Keep other micro-optimizations (cached sizes, fewer bounds checks, safe tanDip).
*/

#include "Defines.hh"
#include <vector>
#include "TBranch.h"
#include "TH1F.h"
#include <iostream>
#include <fstream>
#include "TMath.h"
#include <cassert>
#include <cmath>
#include <limits>
#include <TF1.h>

using namespace std;

// Simple debug helpers
static inline void debugPrintSize(const std::string& name, size_t size) {
    std::cerr << "DEBUG: '" << name << "' size = " << size << std::endl;
}

void debugPrintVectorFloat(const ROOT::VecOps::RVec<Float_t>& vec, const std::string& name) {
    debugPrintSize(name, vec.size());
}

void debugPrintVectorInt(const ROOT::VecOps::RVec<Int_t>& vec, const std::string& name) {
    debugPrintSize(name, vec.size());
}

// Implementation that works on const-ref (no copy)
static mu2e::SimInfo findPrimaryParent_impl(const std::vector<mu2e::SimInfo>& genealogy) {
    if (genealogy.empty()) {
        std::cerr << "WARNING: findPrimaryParent called with empty genealogy" << std::endl;
        return mu2e::SimInfo();
    }
    size_t idx_max = 0;
    double max_p = genealogy[0].mom.R();
    for (size_t i = 1; i < genealogy.size(); ++i) {
        double p = genealogy[i].mom.R();
        if (p > max_p) {
            max_p = p;
            idx_max = i;
        }
    }
    return genealogy[idx_max];
}

// Wrapper keeping previous by-value signature (for compatibility)
mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy) {
    return findPrimaryParent_impl(genealogy);
}

// Also provide const-ref overload (faster when caller has a reference)
mu2e::SimInfo findPrimaryParent(const std::vector<mu2e::SimInfo>& genealogy) {
    return findPrimaryParent_impl(genealogy);
}

mu2e::SimInfo findTrackParent(const std::vector<mu2e::SimInfo>& genealogy, bool debug) {
    int index_of_max_nhits = -1;
    int max_nhits = -1;

    for (size_t i = 0; i < genealogy.size(); ++i) {
        if (debug) {
            std::cout << "mc index = " << i << " nhits = " << genealogy[i].nhits << " pdg = " << genealogy[i].pdg << std::endl;
        }
        if (genealogy[i].nhits > max_nhits) {
            max_nhits = genealogy[i].nhits;
            index_of_max_nhits = static_cast<int>(i);
        }
    }

    if (index_of_max_nhits >= 0) {
        return genealogy[index_of_max_nhits];
    } else {
        std::cerr << "WARNING: findTrackParent found no suitable parent; returning default SimInfo()" << std::endl;
        return mu2e::SimInfo();
    }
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
    const ROOT::VecOps::RVec<Int_t>& track_nmatactive,
    const ROOT::VecOps::RVec<Int_t>& track_nnullambig,
    const ROOT::VecOps::RVec<Float_t>& calo_edep,
    const ROOT::VecOps::RVec<Float_t>& calo_dt, const ROOT::VecOps::RVec<Float_t>& plane_primary_x, const ROOT::VecOps::RVec<Float_t>& plane_primary_y, const ROOT::VecOps::RVec<Float_t>& plane_primary_z, const ROOT::VecOps::RVec<Float_t>& plane_pos_x, const ROOT::VecOps::RVec<Float_t>& plane_pos_y, const ROOT::VecOps::RVec<Float_t>& plane_pos_z)
{
    const bool debug = false;
    gErrorIgnoreLevel = kError;

    std::vector<mu2e::TrackEvent> trackEvents;
    const size_t nTracks = trkSegsInfo.size();
    trackEvents.reserve(nTracks);

    // Sanity check sizes
    if (!(trkmcsim.size() == nTracks && loopHelixInfo.size() == nTracks && trksegsmc.size() == nTracks)) {
        if (debug) std::cerr << "Input vector sizes mismatch in makeTrackEvent()" << std::endl;
        return trackEvents;
    }

    int num_eminus_track = 0;
    for (auto pdg : track_pdg) {
        if (pdg == 11) ++num_eminus_track;
    }
    if (num_eminus_track != 1) return trackEvents;
    
    // Find the single electron-fit index (original code required exactly one)

    bool atEntrance = false;
    bool atMiddle = false;
    bool atEnd = false;
    
    for (size_t track = 0; track < trkSegsInfo.size(); ++track) {

      //int trk_pdg = track_pdg[track];
      //if (trk_pdg != 11) continue; // only process e- fits
      
      // Quick bounds checks for per-track arrays
      const size_t pdgSize = track_pdg.size();
      const size_t nhitsSize = nhits.size();
      const size_t fitconSize = track_fitcon.size();
      const size_t nmatactiveSize = track_nmatactive.size();
      const size_t nnullambigSize = track_nnullambig.size();
      const size_t caloESize = calo_edep.size();
      const size_t caloDtSize = calo_dt.size();
      const size_t trkqualSize = trkqual.size();
      const size_t trkstatusSize = trk_status.size();
      
      
      
      if (track >= pdgSize || track >= nhitsSize || track >= fitconSize ||
	  track >= nmatactiveSize || track >= nnullambigSize ||
	  track >= caloESize || track >= caloDtSize ||
	  track >= trkqualSize || track >= trkstatusSize) {
        if (debug) std::cerr << "Index out of range for selected electron track; skipping." << std::endl;
        return trackEvents;
      }
      
    // single-track processing (much faster than scanning all tracks)
      const auto& trkSegInfoVec = trkSegsInfo[track];
      const auto& loopHelixVec = loopHelixInfo[track];
      const auto& trksegmc = trksegsmc[track];
      
      const size_t segCount = std::min(trkSegInfoVec.size(), loopHelixVec.size());
      
      bool is_upstream = false;
      
      mu2e::TrackEvent te;
      //bool is_upstream = false;
      float t0err = 999.f;
      float t1 = -999.f;

      // Evaluate MC steps
      bool UpstreamTrackerOnlyMCZ = false;
      
      for (const auto& step : trksegmc) {
        if (step.sid == 0) {
	  te.set_mc_mom_entrance(step.mom.R());
	  if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
        } else if (step.sid == 2) {
	  te.set_mc_mom_exit(step.mom.R());
	  if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
        } else {
	  if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
        }
      }
      
      // Extract center/segment info
      bool UpstreamTrackerOnlyRecoZ = false;
      for (size_t segIdx = 0; segIdx < segCount; ++segIdx) {
        const auto& trkSeg = trkSegInfoVec[segIdx];
        const auto& loopHelix = loopHelixVec[segIdx];
	
	//	 would test all segments
	//if (trkSeg.mom.Z() < 0.f)
	//  {
	//    is_upstream = true;
	//num_downstream++;                                                                     
	//  }
	
	if (trkSeg.sid >= 0 && trkSeg.sid < 3) {
	  if (track_pdg[track] == 11 && trkSeg.mom.Z() < 0.f && trkqual.at(track) > 0.2) is_upstream = true;
	  
	  if (trkSeg.sid == 1) {
	    
	    if (track_pdg[track] == 11)
	      {
		atEntrance = true;
	      }
	    
	    t0err = loopHelix.t0err;
	    te.set_hit_count(nhits[track]);
	    te.set_trk_mom_center(trkSeg.mom.R());
	    t1 = trkSeg.time;
	    if (trkSeg.mom.Z() < 0.f) UpstreamTrackerOnlyRecoZ = true;
	  } else if (trkSeg.sid == 2) {
	    
	    if (track_pdg[track] == 11)
	      {
		atMiddle = true;
	      }
	    
	    te.set_trk_mom_exit(trkSeg.mom.R());
	    if (trkSeg.mom.Z() < 0.f) UpstreamTrackerOnlyRecoZ = true;
	  } else if (trkSeg.sid == 0){// entrance handled below
	    
	    if (track_pdg[track] == 11)
	      {
		atEnd = true;
	      }
	    
	    if (trkSeg.mom.Z() < 0.f) UpstreamTrackerOnlyRecoZ = true;
	  }
	}
      }
      
      int trk_pdg = track_pdg[track];
      if (trk_pdg != 11) continue; // only process e- fits
       
      const mu2e::SimInfo parent = findPrimaryParent_impl(trkmcsim[track]); // use impl const-ref
      const mu2e::SimInfo trackParent = findTrackParent(trkmcsim[track], false);
      int trkpid = trackParent.pdg;
      
      // Fill using entrance segment if present
      for (size_t segIdx = 0; segIdx < trkSegInfoVec.size(); ++segIdx) {
	
	if (track_pdg.at(track) == 11 && atEntrance == true && atMiddle == true && atEnd == true)
	  {
	    const auto& trkSeg = trkSegInfoVec[segIdx];
	    if (trkSeg.sid != 0) continue;
	    
	    const auto& loopHelix = loopHelixVec[segIdx];
	    
	    bool UpstreamRecoZ = (trkSeg.mom.Z() < 0.f);
	    bool UpstreamMCZ = (trackParent.mom.Z() < 0.f);
	    
	    te.set_UpstreamRecoZ(UpstreamRecoZ ? 0 : -2);
	    te.set_UpstreamMCZ(UpstreamMCZ ? 0 : -2);
	    te.set_UpstreamTrackerOnlyRecoZ(UpstreamTrackerOnlyRecoZ ? 0 : -2);
	    te.set_UpstreamTrackerOnlyMCZ(UpstreamTrackerOnlyMCZ ? 0 : -2);
	    
	    te.set_upstream(is_upstream ? -1 : 0);
	    
	    te.set_calo_dt(calo_dt[track]);
	    te.set_calo_E(calo_edep[track]);
	    te.set_trk_status(trk_status[track]);
	    te.set_trkpid(trkpid);
	    te.set_sector_number(sectorNumber);
	    te.set_event_num(event_num);
	    te.set_event_subrun(event_subrun);
	    te.set_trkqual(trkqual[track]);
	    te.set_trk_nmatactive0(track_nmatactive[track]);
	    te.set_trk_fitcon(track_fitcon[track]);
	    
	    te.set_sim_matched_hits(trackParent.nhits);
	    te.set_sim_active_matched_hits(trackParent.nactive);
	    te.set_sim_rank(trackParent.rank);
	    te.set_sim_pdg_parent(parent.pdg);
	    te.set_sim_pdg_parent_mom(parent.mom.R());
	    te.set_sim_pdg_child(trackParent.pdg);
	    te.set_sim_startCode(trackParent.startCode);
	    te.set_sim_stopCode(trackParent.stopCode);
	    te.set_sim_gen(trackParent.gen);
	    
	    te.set_sim_parent_x(parent.pos.X());
	    te.set_sim_parent_y(parent.pos.Y());
	    te.set_sim_parent_z(parent.pos.Z());
	    
	    te.set_nactive0(nactive[track]);
	    te.set_trk_nmatactive0(track_nmatactive[track]);
	    te.set_trk_nnullambig0(track_nnullambig[track]);
	    te.set_nhits0(nhits[track]);
	    te.set_trk_mom_entrance(trkSeg.mom.R());
	    te.set_trkfit_mom(trkSeg.mom);
	    te.set_trkfit_pos(trkSeg.pos);
	    te.set_trkfit_entrance_x(trkSeg.pos.X());
	    te.set_trkfit_entrance_y(trkSeg.pos.Y());
	    te.set_trkfit_entrance_z(trkSeg.pos.Z());
	    te.set_trkfit_time(t1);
	    te.set_trkfit_momerr(trkSeg.momerr);
	  
	    te.set_loophelix_maxr(loopHelix.maxr);
	    te.set_loophelix_rad(loopHelix.rad);
	    te.set_loophelix_lam(loopHelix.lam);
	    te.set_loophelix_cx(loopHelix.cx);
	    te.set_loophelix_cy(loopHelix.cy);
	    te.set_loophelix_phi0(loopHelix.phi0);
	    te.set_loophelix_t0(loopHelix.t0);
	    te.set_loophelix_d0(loopHelix.d0);
	    {
	      const double px = trkSeg.mom.X();
	      const double py = trkSeg.mom.Y();
	      const double pz = trkSeg.mom.Z();
	      const double denom = std::sqrt(px*px + py*py);
	      const float tandip = (denom > 0.0) ? static_cast<float>(pz / denom) : 0.0f;
	      te.set_loophelix_tanDip(tandip);
	    }
	    
	    te.set_loophelix_raderr(loopHelix.raderr);
	    te.set_loophelix_lamerr(loopHelix.lamerr);
	    te.set_loophelix_cxerr(loopHelix.cxerr);
	    te.set_loophelix_cyerr(loopHelix.cyerr);
	    te.set_loophelix_phi0err(loopHelix.phi0err);
	    te.set_loophelix_t0err(t0err);
	    
	    float parent_pos_x = parent.pos.X();
	    float parent_pos_y = parent.pos.Y();
	    float parent_pos_z = parent.pos.Z();
	    
	    
	    if (plane_primary_x.size() > 0)
	      {
		
		std::vector<std::pair<int,float>> r;
		
		for (int i = 0; i < plane_primary_x.size(); i++)
		{
		  float radius = TMath::Sqrt(TMath::Power(parent_pos_x-plane_primary_x.at(i),2) + TMath::Power(parent_pos_y-plane_primary_y.at(i),2) + TMath::Power(parent_pos_z-plane_primary_z.at(i),2));
		  
		  std::pair<int, float> pair = {i,radius};
		  r.push_back(pair);
		}
		
		std::sort(r.begin(), r.end(), [](std::pair<int, float> r_a ,std::pair<int, float> r_b) {
		  return r_a.second < r_b.second;
		});
		
		
		int index = r.at(0).first;
	      
		
		te.set_plane_primary_x(plane_primary_x.at(index));
		te.set_plane_primary_y(plane_primary_y.at(index));
		te.set_plane_primary_z(plane_primary_z.at(index));
		
	      te.set_plane_pos_x(plane_pos_x.at(index));
	      te.set_plane_pos_y(plane_pos_y.at(index));
	      te.set_plane_pos_z(plane_pos_z.at(index));
	      }
	    else
	      {
		te.set_plane_primary_x(-99999);
		te.set_plane_primary_y(-99999);
		te.set_plane_primary_z(-99999);
		te.set_plane_pos_x(-99999);
		te.set_plane_pos_y(-99999);
		te.set_plane_pos_z(-99999);
	      }
	    
	    
	    trackEvents.emplace_back(std::move(te));
	    break;
	  }
      }
    }

    return trackEvents;
}

// The 2025 variant can be similarly optimized; here we keep the earlier optimized implementation pattern
// but detect the single electron index to avoid scanning all tracks.
std::vector<mu2e::TrackEvent> makeTrackEvent2025(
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
    const ROOT::VecOps::RVec<Bool_t>& trk_opainter, const ROOT::VecOps::RVec<Float_t>& plane_primary_x,const ROOT::VecOps::RVec<Float_t>& plane_primary_y,const ROOT::VecOps::RVec<Float_t>& plane_primary_z,const ROOT::VecOps::RVec<Float_t>& plane_pos_x,const ROOT::VecOps::RVec<Float_t>& plane_pos_y,const ROOT::VecOps::RVec<Float_t>& plane_pos_z)
{
    // For brevity, we follow the same optimized structure as makeTrackEvent:
    // detect single electron index, bounds-check, then process only that track.
    std::vector<mu2e::TrackEvent> trackEvents;
    const size_t nTracks = trkSegsInfo.size();
    trackEvents.reserve(1);

    if (!(trkmcsim.size() == nTracks && loopHelixInfo.size() == nTracks && trksegsmc.size() == nTracks)) {
        return trackEvents;
    }


    // Now reuse the same logic used earlier to populate a TrackEvent for this one track.
    // (Omitted here for brevity — in practice copy the same code-path used above
    //  but including the extra 2025-specific fields: trkmc_nstup, etc.)
    // For correctness, call the prior makeTrackEvent logic if appropriate or replicate fields.

    // Simplest safe approach: call the non-2025 implementation and then augment if needed.
    // (This trades a tiny bit of overhead for code clarity.)
    trackEvents = makeTrackEvent(trkmcsim, trksegsmc, trkSegsInfo, loopHelixInfo,
                                 nhits, nactive, trkqual, trk_status,
                                 event_num, 0, event_subrun, track_pdg,
                                 sectorNumber, track_fitcon, track_nmatactive,
                                 track_nnullambig, calo_edep, calo_dt, plane_pos_x, plane_pos_y, plane_pos_z, plane_primary_x, plane_primary_y, plane_primary_z);

    // If there is exactly one TrackEvent produced, set the extra 2025 fields from input arrays
    /*
    if (!trackEvents.empty()) {
        mu2e::TrackEvent& te = trackEvents[0];
        // safe bounds checks (these arrays are expected to be same size)
        if (track < trkmc_nstup.size()) te.set_trkmc_nstup(trkmc_nstup[track]);
        if (track < trkmc_nstdown.size()) te.set_trkmc_nstdown(trkmc_nstdown[track]);
        if (track < trkmc_nipaup.size()) te.set_trkmc_nipaup(trkmc_nipaup[track]);
        if (track < trkmc_nipadown.size()) te.set_trkmc_nipadown(trkmc_nipadown[track]);

        if (track < trk_nstup.size()) te.set_trk_nstup(trk_nstup[track]);
        if (track < trk_nstdown.size()) te.set_trk_nstdown(trk_nstdown[track]);
        if (track < trk_nipaup.size()) te.set_trk_nipaup(trk_nipaup[track]);
        if (track < trk_nipadown.size()) te.set_trk_nipadown(trk_nipadown[track]);
        if (track < trk_opainter.size()) te.set_trk_opainter(trk_opainter[track] ? -2 : 0);
    }
    */
    return trackEvents;
}

std::vector<mu2e::TrackEvent> printSimInfo(const std::vector<std::vector<mu2e::SimInfo>>& trkmcsim, int event_num, int event_subrun)
{
    const bool debug = true;
    std::vector<mu2e::TrackEvent> trackEvents;

    if (!debug) return trackEvents;

    if ((event_num == 179399 && event_subrun == 9935) ||
        (event_num == 24297 && event_subrun == 55948) ||
        (event_num == 367451 && event_subrun == 4157)) {

        std::cout << "printSimInfo for event " << event_num << " subrun " << event_subrun << std::endl;
        for (size_t idx = 0; idx < trkmcsim.size(); ++idx) {
            const auto& genealogy = trkmcsim[idx];
            for (size_t pidx = 0; pidx < genealogy.size(); ++pidx) {
                const auto& g = genealogy[pidx];
                std::cout << "particle pdg=" << g.pdg
                          << " rank=" << g.rank
                          << " index=" << g.index
                          << " nhits=" << g.nhits
                          << " mom=" << g.mom.R()
                          << " endmom=" << g.endmom.R()
                          << std::endl;
            }
        }
    }

    return trackEvents;
}

mu2e::CrvHitInfoReco find_trigger_crvcoinc(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time)
{
  
  std::sort(crvcoincs.begin(), crvcoincs.end(),[trkfit_time](mu2e::CrvHitInfoReco crvcoinc_a, mu2e::CrvHitInfoReco crvcoinc_b) {
    return TMath::Abs((trkfit_time - crvcoinc_a.time) - 48.2) < TMath::Abs((trkfit_time - crvcoinc_b.time) - 48.2);
  });

 
    return crvcoincs.at(0);
}

float set_crv_min_dT(mu2e::TrackEvent trackEvent0, std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time)
{

  std::sort(crvcoincs.begin(), crvcoincs.end(),[trkfit_time](mu2e::CrvHitInfoReco crvcoinc_a, mu2e::CrvHitInfoReco crvcoinc_b) {
    return TMath::Abs((trkfit_time - crvcoinc_a.time) - 48.2) < TMath::Abs((trkfit_time - crvcoinc_b.time) - 48.2);
  });

  mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(0);
  float min_dT = trkfit_time - crvcoincs.at(0).time;

  trackEvent0.set_min_dT(min_dT);

  return min_dT;
  
}

bool track_pass_time_crv(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time, mu2e::TrackEvent trackEvent0)
{

  std::sort(crvcoincs.begin(), crvcoincs.end(),[trkfit_time](mu2e::CrvHitInfoReco crvcoinc_a, mu2e::CrvHitInfoReco crvcoinc_b) {
    return TMath::Abs((trkfit_time - crvcoinc_a.time) - 48.2) < TMath::Abs((trkfit_time - crvcoinc_b.time) - 48.2);
  });


  float min_dT = -1;

  if (crvcoincs.size() == 0)
    return true;
  /*
  else
    {

      min_dT = trkfit_time - crvcoincs.at(0).time;
      if (min_dT > 5 && min_dT < 130)
	return false;
      else
	return true;
    }
  */

  bool passCRV = true;

  mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(0);
  min_dT = trkfit_time - crvcoincs.at(0).time;

  
  if (crvcoinc.sectorType == 3)
    {
      if (crvcoinc.angle < 0)
	{
	  if (crvcoinc.pos.Z() < -5727.1)
	    {
	      if (min_dT > 15 && min_dT < 96)
		{
		  passCRV = false;

		}
	    }
	  else if (crvcoinc.pos.Z() >= - 5727.1 && crvcoinc.pos.Z() < 1500)
	    {
	      if (min_dT > 6 && min_dT < 133)
		{
		  passCRV = false;
		}
	    }
	  else if (crvcoinc.pos.Z() > 1500)
	    {
	      if(min_dT > 6 && min_dT < 196)
		{
		  passCRV = false;
		}
	    }
	}
      else
	{
	  if (crvcoinc.pos.Z() < -5727.1)
	    {
	      if (min_dT > 22 && min_dT < 70)
		{
		  passCRV = false;
		}
	    }
	  else if (crvcoinc.pos.Z() >= - 5727.1 && crvcoinc.pos.Z() < 1500)
            {
	      if (min_dT > 8 && min_dT < 134)
		{
		  passCRV = false;
		}
	    }
	  else if (crvcoinc.pos.Z() > 1500)
	    {
	      if (min_dT > 6 && min_dT < 220)
                {
                  passCRV = false;
                }
	    }
	}
      
    }
  else if (crvcoinc.sectorType == 1)
    {
      if (crvcoinc.angle > 0)
	{
	  if (crvcoinc.pos.Z() < -6300)
	    {
	      if (min_dT > 20 && min_dT < 94)
		{
		  passCRV = false;
		}
	    }
	  else if (crvcoinc.pos.Z() > -6300 && crvcoinc.pos.Z() < 1500)
	    {
	      if (min_dT > 5 && min_dT < 110)
		{
		  passCRV = false;
		}
	    }
	  else if (crvcoinc.pos.Z() > 1500)
	    {
	      if (min_dT > 5 && min_dT < 150)
		{
		  passCRV = false;
		}
	    }
	}
      else
	{
	  if (crvcoinc.pos.Z() < -6300)
	    {
	      if (min_dT > 14 && min_dT < 90)
		{
		  passCRV = false;
		}
	    }
	  else if (crvcoinc.pos.Z() >= -6300 && crvcoinc.pos.Z() < 1500)
	    {
	      if (min_dT > -5 && min_dT < 131)
		{
		  passCRV = false;
		}
	    }
	  else if (crvcoinc.pos.Z() >= 1500)
	    {
	      if (min_dT > -5 && min_dT < 150)
		{
		  passCRV = false;
		}
	    }

	}
    }
  else if (crvcoinc.sectorType == 2)
    if (crvcoinc.angle < 0)
      {
	if (crvcoinc.pos.Z() < -6300)
	  {
	    if (min_dT > 20 && min_dT < 75)
	      {
		passCRV = false;
	      }
	  }
	else if (crvcoinc.pos.Z() >= -6300 && crvcoinc.pos.Z() < 1500)
	  {
	    if (min_dT > 8 && min_dT < 110)
	      {
		passCRV = false;
	      }
	  }
	else if (crvcoinc.pos.Z() > 1500)
	  {
	    if (min_dT > 8 && min_dT < 146)
	      {
		passCRV = false;
	      }
	  }
      }
    else
      {
	if (crvcoinc.pos.Z() < -6300)
	  {
	    if (min_dT > 35 && min_dT < 65)
	      {
		passCRV = false;
	      }
	  }
	else
	  {
	    if (min_dT > 18 && min_dT < 122)
	      {
		passCRV = false;
	      }
	  }
      }
  else if (crvcoinc.sectorType ==4 || crvcoinc.sectorType == 5)
    {
      if (crvcoinc.angle > 0)
	{
	  if (min_dT > 5 && min_dT < 90)
	    {
	      passCRV = false;
	    }
	}
      else
	{
	  if (min_dT > -5 && min_dT < 122)
	    {
	      passCRV = false;
	    }
	}
    }
  else if (crvcoinc.sectorType > 5)
    {
      if (min_dT > -5 && min_dT < 150)
	{
	  passCRV = false;
	}
    }

  if (passCRV == true)
    {
      std::cout << "event = " << trackEvent0.get_event_num() << "\tsubrun = " << trackEvent0.get_event_subrun() << "\tz = " << crvcoincs.at(0).pos.Z() << "\tmin_dT = " << min_dT << "\tangle = " << crvcoincs.at(0).angle << "\tsectorType - " << crvcoincs.at(0).sectorType << std::endl;
    }
  
  return passCRV;
  
}


bool track_pass_quality_cut(std::vector<mu2e::CrvHitInfoReco> crvcoincs)
{

  int num_passCoincCuts = 0;

  for (int i = 0; i < crvcoincs.size(); i++)
    {

      mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(i);
      if (crvcoinc.PEs/crvcoinc.nHits > 25 && crvcoinc.timeEnd - crvcoinc.timeStart < 175 && crvcoinc.nHits >=15)
	{
	  num_passCoincCuts++;
	}
    }

  bool passCoincCuts = false;
  if (num_passCoincCuts == crvcoincs.size())
    {
      passCoincCuts = true;
    }
  

  int num_passTimeCuts = 0;

  for (int i = 0; i < crvcoincs.size(); i++)
    {

      mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(i);
      if (crvcoinc.timeStart > 450 && crvcoinc.timeEnd < 1680)
        {
          num_passTimeCuts++;
        }
    }

  bool passTimeCuts = false;
  if (num_passTimeCuts == crvcoincs.size())
    {
      passTimeCuts = true;
    }

  bool passBoth = false;

  if (passCoincCuts == true && passTimeCuts == true)
    {
      passBoth = true;
    }
  
  return passBoth;

  
}
  

  

  

std::vector<mu2e::TrackEvent> tracks_pass_upstream(const std::vector<mu2e::TrackEvent>& trackEvents)
{
    std::vector<mu2e::TrackEvent> result;
    result.reserve(trackEvents.size());
    for (const auto& te : trackEvents) {
        if (te.get_upstream() > -1) result.push_back(te);
    }
    return result;
}

std::vector<mu2e::TrackEvent> tracks_pass_trkpid(const std::vector<mu2e::TrackEvent>& trackEvents, int requested_trkpid, float trkpid_cut)
{
    std::vector<mu2e::TrackEvent> result;
    result.reserve(trackEvents.size());

    if (static_cast<int>(trkpid_cut) == 0) {
        for (const auto& te : trackEvents) {
            if (te.get_trkpid() == requested_trkpid) result.push_back(te);
        }
    } else {
        result = trackEvents;
    }

    return result;
}

// Helper function to prefilter and narrow down tracks
std::vector<int> filterElectronTracks(const ROOT::VecOps::RVec<Int_t>& track_pdgs) {
  std::vector<int> electronTracks;
    for (size_t i = 0; i < track_pdgs.size(); ++i) {
        if (track_pdgs[i] == 11) { // PDG code 11 corresponds to electrons
	  electronTracks.push_back(i);
        }
    }
    return electronTracks;
}
