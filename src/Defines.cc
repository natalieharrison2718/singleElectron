#include "Defines.hh"
#include <vector>
#include "TBranch.h"
#include "TH1F.h"
#include <iostream>
#include <fstream>
#include "TMath.h"
#include <cassert>
#include <iostream>
#include <cmath>
#include <limits>
#include <TF1.h>
#include <fstream>
#include <tbb/parallel_for.h>
#include <tbb/blocked_range.h>
#include <tbb/parallel_sort.h>
using namespace std;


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
                                             const ROOT::VecOps::RVec<Float_t>& calo_dt,
                                             const ROOT::VecOps::RVec<Int_t>& trkmc_nstup,
                                             const ROOT::VecOps::RVec<Int_t>& trkmc_nstdown,
					     const ROOT::VecOps::RVec<Int_t>& trkmc_nipaup,
                                             const ROOT::VecOps::RVec<Int_t>& trkmc_nipadown,
                                             const ROOT::VecOps::RVec<Int_t>& trk_nstup,
                                             const ROOT::VecOps::RVec<Int_t>& trk_nstdown,
                                             const ROOT::VecOps::RVec<Int_t>& trk_nipaup,
                                             const ROOT::VecOps::RVec<Int_t>& trk_nipadown,
                                             const ROOT::VecOps::RVec<Bool_t>& trk_opainter)
{

  gErrorIgnoreLevel = kError;

  std::vector<mu2e::TrackEvent> trackEvents;
  trackEvents.reserve(trkSegsInfo.size());

  // check they are the same size                                                                                
  if (!(trkmcsim.size() == trkSegsInfo.size() && trkmcsim.size() == loopHelixInfo.size() && trkmcsim.size() == trksegsmc.size()))
    return trackEvents;

  bool is_upstream = false;
  int num_eminus_track = 0;

  // count the e- track fits that succeeded and aren't garbage                                                                     
  for (int i = 0; i < track_pdg.size(); i++)
    {
      if (track_pdg.at(i)==11 && trkqual.at(i) > 0.1)
        num_eminus_track++;
    }

  // if there is more than one e- track fit, return                                                              
  if (num_eminus_track != 1)
    return trackEvents;

#pragma omp parallel for
  // loop through tracks, only create a trackEvent for the e- hypothesis fit                                     
  //  for (int track = 0; track < trkSegsInfo.size(); track++)
  // {

  // Thread-safe aggregation using thread-local storage.
  std::vector<std::vector<mu2e::TrackEvent>> localResults(tbb::this_task_arena::max_concurrency());
 

  tbb::parallel_for(tbb::blocked_range<size_t>(0, trkSegsInfo.size()),
    [&](const tbb::blocked_range<size_t>& r) {
      size_t threadIndex = tbb::this_task_arena::current_thread_index();
      auto& threadEvents = localResults[threadIndex]; // Thread-local `std::vector`.
      
      for (size_t track = r.begin(); track < r.end(); ++track) {
	
        if (track_pdg.at(track) == 11) // e- fit                                                                                           
          {
	    const std::vector<mu2e::TrkSegInfo>& trkSegInfo = trkSegsInfo.at(track);
	    
	    for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
              {
		
                const auto& trkSeg = trkSegInfo.at(track_seg_num);
		
                if (trkSeg.sid >= 0 && trkSeg.sid <3)
                  {
		    
                    if (trkSeg.mom.Z() < 0)
                      {
                        is_upstream = true;
                      }
		  }
	      }
	  }
      }
      
   
		    
		    
		    

		    
		    for (size_t track = r.begin(); track < r.end(); ++track) {
  
	if (track_pdg.at(track) == 11) // e- fit
	  {

	    mu2e::TrackEvent trackEvent;

	    const std::vector<mu2e::TrkSegInfo>& trkSegInfo = trkSegsInfo.at(track); 


	    bool atEntrance = false;
	    bool atCenter = false;
	    bool atEnd = false;
	    bool MCatEntrance = false;
	    bool MCatCenter = false;
	    bool MCatExit = false;
	    
	    float trk_p_center = -999;
	    float trk_p_exit = -999;
	    float trk_p_ent = -999;
	    float t1 = -999;
	    
	    float t0err = 99999999999999;
	    float t0err1 = 99999999999999;
	    float t0err2 = 99999999999999;
	    float mc_p_exit = -999;
	    float mc_p_ent = -999;
	    
	    
	    std::vector<mu2e::SurfaceStepInfo> trksegmc(trksegsmc.at(track));
	    trksegmc.reserve(trksegsmc.size()); // added for optimization
	    
#pragma omp parallel for
	    // populate trackEvent MC momentum of track segments                                                   
	    for (int mc_index = 0; mc_index < trksegmc.size(); mc_index++)
	      {
		if (trksegmc.at(mc_index).sid == 0)
		  {
		    MCatEntrance = true;
		    trackEvent.set_mc_mom_entrance(trksegmc.at(mc_index).mom.R());
		  }
		else if (trksegmc.at(mc_index).sid == 1)
		  {
		    MCatCenter = true;
		  }
		else if (trksegmc.at(mc_index).sid == 2)
		  {
		    MCatExit = true;
		    trackEvent.set_mc_mom_exit(trksegmc.at(mc_index).mom.R());
		  }
	      }
	    
	    const std::vector<mu2e::LoopHelixInfo>& loopHelicies = loopHelixInfo.at(track);
	    
	    // populate information for trackEvent regarding quantities at the different track segments.           
	    // identify that the track went through the beginning, middle, and end                                 
#pragma omp parallel for
	    
	    for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
	      {
		
		const auto& trkSeg = trkSegInfo.at(track_seg_num);
		const auto& loopHelix = loopHelicies.at(track_seg_num);
		
		if (trkSeg.sid >= 0 && trkSeg.sid <3)
		  {
		    /*
		    if (trkSeg.mom.Z() < 0)
		      {
			is_upstream = true;
		      }
		    */
		    if (trkSeg.sid == 0)
		      {
			t0err1 = loopHelix.t0err;
			atEntrance = true;
		      }
		    else if (trkSeg.sid == 1)
		      {
			t0err = loopHelix.t0err;
			atCenter = true;
			
			trackEvent.set_hit_count(nhits.at(track));
			trackEvent.set_trk_mom_center(trkSeg.mom.R());
			t1 = trkSeg.time;
		      }
		    else if (trkSeg.sid == 2)
		      {
			t0err2 = loopHelix.t0err;
			atEnd = true;
                      trackEvent.set_trk_mom_exit(trkSeg.mom.R());
		      }
                }
		
	      }

	    // check track is at all three surfaces of detector. 
	    // if (atEntrance == true && atCenter == true && atEnd == true)
	    //{
		
#pragma omp parallel for
		for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
		  {
		    
		    mu2e::SimInfo parent = findPrimaryParent(trkmcsim.at(track)); // find cosmic parent particle (muon, neutron, proton, etc.)                                                                                         
		    mu2e::SimInfo trackParent = findTrackParent(trkmcsim.at(track),false); // find track parent (muon or electron mostly) that produces the track using max nhits to find track parent.                                
		    
		    int trkpid = trackParent.pdg; // to replace with trkpid algorithm (NN)
		    
		    if (calo_dt.size() <= track || calo_edep.size() <= track || nhits.size() <= track || track_fitcon. \
			size() <= track ||  track_nmatactive.size() <= track || track_nnullambig.size() <= track)
		      {
			
			DEBUG("Vector size mismatch");
		      }
		    
		    // only looking at quantities for trackEvent at entrance of tracker now                                               
		    if (trkSegInfo.at(track_seg_num).sid == 0)
		      {
			
			const auto& trkSeg = trkSegInfo.at(track_seg_num);
			const auto& loopHelix = loopHelicies.at(track_seg_num);
			
			// populate trackEvents upstream field                                                         
			if (is_upstream == true)
			  trackEvent.set_upstream(-1);
			else
			  trackEvent.set_upstream(0);
			
			// populating fields below                                                                     
			
			trackEvent.set_calo_dt(calo_dt.at(track));
			trackEvent.set_calo_E(calo_edep.at(track));
			trackEvent.set_trk_status(trk_status.at(track));
			trackEvent.set_trkpid(trkpid);
			trackEvent.set_sector_number(sectorNumber); // location of first MC steps \
								    	\
								    
			trackEvent.set_event_num(event_num);
			trackEvent.set_event_subrun(event_subrun);
			trackEvent.set_trkqual(trkqual.at(track));
			
			trackEvent.set_trk_nmatactive0(track_nmatactive.at(track));
			trackEvent.set_trk_fitcon(track_fitcon.at(track));
			
			trackEvent.set_sim_matched_hits(trackParent.nhits);
			trackEvent.set_sim_active_matched_hits(trackParent.nactive);
			trackEvent.set_sim_rank(trackParent.rank);
			trackEvent.set_sim_pdg_parent(parent.pdg);
			trackEvent.set_sim_pdg_parent_mom(parent.mom.R());
			trackEvent.set_sim_pdg_child(trackParent.pdg);
			trackEvent.set_sim_startCode(trackParent.startCode);
			trackEvent.set_sim_stopCode(trackParent.stopCode);
			trackEvent.set_sim_gen(trackParent.gen);
			
			trackEvent.set_sim_parent_x(parent.pos.X()); // note this is cosmic parent. should name method sim_pdg_parent_x
			trackEvent.set_sim_parent_y(parent.pos.Y());
			trackEvent.set_sim_parent_z(parent.pos.Z());
			trackEvent.set_nactive0(nactive.at(track));
			trackEvent.set_trk_nmatactive0(track_nmatactive.at(track));
			trackEvent.set_trk_nnullambig0(track_nnullambig.at(track));
			trackEvent.set_nhits0(nhits.at(track));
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
			trackEvent.set_loophelix_d0(loopHelix.d0); // d0_value = TMath::Sqrt(lh_cx*lh_cx + lh_cy*lh_cy) - TMath::Abs(lh_rad);
			
			float xy_norm = TMath::Sqrt(trkSeg.mom.X() * trkSeg.mom.X() + trkSeg.mom.Y() * trkSeg.mom.Y());
			trackEvent.set_loophelix_tanDip(trkSeg.mom.Z() / xy_norm);
			
			trackEvent.set_loophelix_raderr(loopHelix.raderr);
			trackEvent.set_loophelix_lamerr(loopHelix.lamerr);
			trackEvent.set_loophelix_cxerr(loopHelix.cxerr);
			trackEvent.set_loophelix_cyerr(loopHelix.cyerr);
			trackEvent.set_loophelix_phi0err(loopHelix.phi0err);
			
			// these variables are used in the newer SU2025 cutset.                                                           
			if (track < trkmc_nstup.size()) trackEvent.set_trkmc_nstup(trkmc_nstup[track]);
			if (track < trkmc_nstdown.size()) trackEvent.set_trkmc_nstdown(trkmc_nstdown[track]);
			if (track < trkmc_nipaup.size()) trackEvent.set_trkmc_nipaup(trkmc_nipaup[track]);
			if (track < trkmc_nipadown.size()) trackEvent.set_trkmc_nipadown(trkmc_nipadown[track]);
			
			if (track < trk_nstup.size()) trackEvent.set_trk_nstup(trk_nstup[track]);
			if (track < trk_nstdown.size()) trackEvent.set_trk_nstdown(trk_nstdown[track]);
			if (track < trk_nipaup.size()) trackEvent.set_trk_nipaup(trk_nipaup[track]);
			if (track < trk_nipadown.size()) trackEvent.set_trk_nipadown(trk_nipadown[track]);
			if (track < trk_opainter.size()) trackEvent.set_trk_opainter(trk_opainter[track] ? -2 : 0);
			
			
#pragma omp critical
			threadEvents.emplace_back(std::move(trackEvent));
		      }
		  }
		//}
	  }
	
      }
    });

  for (const auto& threadEvents : localResults) {
    trackEvents.insert(trackEvents.end(), threadEvents.begin(), threadEvents.end());
  } 

  return trackEvents;
  
}

		  
		  

		  
std::vector<mu2e::TrackEvent> makeTrackEvent_Plane(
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
					     const ROOT::VecOps::RVec<Bool_t>& trk_opainter,
					     const ROOT::VecOps::RVec<Float_t>& plane_primary_x, const ROOT::VecOps::RVec<Float_t>& plane_primary_y, const ROOT::VecOps::RVec<Float_t>& plane_primary_z, const ROOT::VecOps::RVec<Float_t>& plane_pos_x, const ROOT::VecOps::RVec<Float_t>& plane_pos_y, const ROOT::VecOps::RVec<Float_t>& plane_pos_z)
{

  
  bool debug = false;
  gErrorIgnoreLevel = kError;
  
  // reserve a size for track events that is the size of the number of tracks. There will be f \
  ewer.                                                                                                                                          
  std::vector<mu2e::TrackEvent> trackEvents;
  trackEvents.reserve(trkSegsInfo.size());
  
  if (debug) { std::cout << "Defines #1" << std::endl;}

  // check they are the same size                                                              
  if (!(trkmcsim.size() == trkSegsInfo.size() && trkmcsim.size() == loopHelixInfo.size() && trkmcsim.size() == trksegsmc.size()))
    return trackEvents;
   
  bool is_upstream = false;
  int num_eminus_track = 0;

  // count the e- track fits that succeeded.
  for (int i = 0; i < track_pdg.size(); i++)
    {
      if (track_pdg.at(i)==11 && trkqual.at(i) > 0.1)
	num_eminus_track++;
    }

  // if there is more than one e- track fit, return
  if (num_eminus_track != 1)
    return trackEvents;

  // find if there any upstream tracks in the event
  // loop through tracks

  #pragma omp parallel for
  // loop through tracks, only create a trackEvent for the e- hypothesis fit
  tbb::parallel_for(tbb::blocked_range<size_t>(0, trkSegsInfo.size()),
    [&](const tbb::blocked_range<size_t>& r) {
        for (size_t track = r.begin(); track < r.end(); ++track) {
           
      int trk_pdg = track_pdg.at(track); // pdg of trkfit hypothesis 
      
      if (trk_pdg == 11) // e- fit                                                             
	{

	  mu2e::TrackEvent trackEvent;
	  
	  const std::vector<mu2e::TrkSegInfo>& trkSegInfo = trkSegsInfo.at(track);                                        
                      	  
	  bool atEntrance = false;
	  bool atCenter = false;
	  bool atEnd = false;
	  bool MCatEntrance = false;
	  bool MCatCenter = false;
	  bool MCatExit = false;
	  
	  float trk_p_center = -999;
	  float trk_p_exit = -999;
	  float trk_p_ent = -999;
	  float t1 = -999;
	  
	  float t0err = 99999999999999;
	  float t0err1 = 99999999999999;
	  float t0err2 = 99999999999999;
	  float mc_p_exit = -999;
	  float mc_p_ent = -999;

	  std::vector<mu2e::SurfaceStepInfo> trksegmc(trksegsmc.at(track));
	  trksegmc.reserve(trksegsmc.size()); // added

#pragma omp parallel for
	  // populate trackEvent MC momentum of track segments
	  for (int mc_index = 0; mc_index < trksegmc.size(); mc_index++)
	    {
	      if (trksegmc.at(mc_index).sid == 0)
		{
		  MCatEntrance = true;
		  trackEvent.set_mc_mom_entrance(trksegmc.at(mc_index).mom.R());
		}
	      else if (trksegmc.at(mc_index).sid == 1)
		{
		  MCatCenter = true;
		}
	      else if (trksegmc.at(mc_index).sid == 2)
		{
		  MCatExit = true;
		  trackEvent.set_mc_mom_exit(trksegmc.at(mc_index).mom.R());
		}
	    }
	  

	  

	  const std::vector<mu2e::LoopHelixInfo>& loopHelicies = loopHelixInfo.at(track);
	  
	  // populate information for trackEvent regarding quantities at the different track segments.
	  // identify that the track went through the beginning, middle, and end
#pragma omp parallel for
	  for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
	    {

	      const auto& trkSeg = trkSegInfo.at(track_seg_num);
	      const auto& loopHelix = loopHelicies.at(track_seg_num);
	      
	      if (trkSeg.sid >= 0 && trkSeg.sid <3)
		{

                  if (trkSeg.mom.Z() < 0)
                    {
                      is_upstream = true;
                    }
		  
		  if (trkSeg.sid == 0)
		    {
		      t0err1 = loopHelix.t0err;
		      atEntrance = true;
		    }
		  else if (trkSeg.sid == 1)
		    {
		      t0err = loopHelix.t0err;
		      atCenter = true;
		      
		      trackEvent.set_hit_count(nhits.at(track));
		      trackEvent.set_trk_mom_center(trkSeg.mom.R());
		      t1 = trkSeg.time;
		    }
		  else if (trkSeg.sid == 2)
		    {
		      t0err2 = loopHelix.t0err;
		      atEnd = true;
		      trackEvent.set_trk_mom_exit(trkSeg.mom.R());
		    }
		}
	      
	    }
	  
	  
	  
	  if (debug) { std::cout << "Defines #8" << std::endl;}


	  // loop through track segments again. will populate the remaining quantities of trackEvent with information from entrance (sid = 0)

	  if (atEntrance == true && atCenter == true && atEnd == true)
	    {
#pragma omp parallel for
	      for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
		{

	      mu2e::SimInfo parent = findPrimaryParent(trkmcsim.at(track)); // find cosmic parent particle (muon, neutron, proton, etc.)
	      mu2e::SimInfo trackParent = findTrackParent(trkmcsim.at(track),false); // find track parent (muon or electron mostly) that produces the track using max nhits to find track parent.

	      int trkpid = trackParent.pdg;
	      
	      if (debug) { std::cout << "Defines #9" << std::endl;}

	      // safety
	      if (calo_dt.size() <= track || calo_edep.size() <= track || nhits.size() <= track || track_fitcon.size() <= track ||  track_nmatactive.size() <= track || track_nnullambig.size() <= track)
		{
		  std::cerr << "Vector size mismatch!" << std::endl;
		  continue;
		}

	      // only looking at quantities for trackEvent at entrance of tracker now
	      if (trkSegInfo.at(track_seg_num).sid == 0)
		{
		  
		  const auto& trkSeg = trkSegInfo.at(track_seg_num);
		  const auto& loopHelix = loopHelicies.at(track_seg_num);
		  
		  if (debug) { std::cout << "Defines #10" << std::endl;}
		  

		  // populate trackEvents upstream field
		  if (is_upstream == true)
		    trackEvent.set_upstream(-1);
		  else
		    trackEvent.set_upstream(0);

		  // populating fields below
      
		  trackEvent.set_calo_dt(calo_dt.at(track));
		  trackEvent.set_calo_E(calo_edep.at(track));
		  trackEvent.set_trk_status(trk_status.at(track));
		  trackEvent.set_trkpid(trkpid);
		  trackEvent.set_sector_number(sectorNumber); // location of first MC steps                                                                                                                                             
		  trackEvent.set_event_num(event_num);
		  trackEvent.set_event_subrun(event_subrun);
		  trackEvent.set_trkqual(trkqual.at(track));
		  
		  trackEvent.set_trk_nmatactive0(track_nmatactive.at(track));
		  trackEvent.set_trk_fitcon(track_fitcon.at(track));
		  
		  
		  trackEvent.set_sim_matched_hits(trackParent.nhits);
		  trackEvent.set_sim_active_matched_hits(trackParent.nactive);
		  trackEvent.set_sim_rank(trackParent.rank);
		  trackEvent.set_sim_pdg_parent(parent.pdg);
		  trackEvent.set_sim_pdg_parent_mom(parent.mom.R());
		  trackEvent.set_sim_pdg_child(trackParent.pdg);
		  trackEvent.set_sim_startCode(trackParent.startCode);
		  trackEvent.set_sim_stopCode(trackParent.stopCode);
		  trackEvent.set_sim_gen(trackParent.gen);
		  
		  trackEvent.set_sim_parent_x(parent.pos.X()); // note this is cosmic parent. should name method sim_pdg_parent_x                                                                                                       
		  trackEvent.set_sim_parent_y(parent.pos.Y());
		  trackEvent.set_sim_parent_z(parent.pos.Z());
		  trackEvent.set_nactive0(nactive.at(track));
		  trackEvent.set_trk_nmatactive0(track_nmatactive.at(track));
		  trackEvent.set_trk_nnullambig0(track_nnullambig.at(track));
		  trackEvent.set_nhits0(nhits.at(track));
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
		  // d0_value = TMath::Sqrt(lh_cx*lh_cx + lh_cy*lh_cy) - TMath::Abs(lh_rad);                                                                                                                                            
		  trackEvent.set_loophelix_d0(loopHelix.d0);
		  //trackEvent.set_loophelix_tanDip(loopHelixInfo.at(track).at(track_seg_num).tanDip);

		  float xy_norm = TMath::Sqrt(trkSeg.mom.X() * trkSeg.mom.X() + trkSeg.mom.Y() * trkSeg.mom.Y());
		  trackEvent.set_loophelix_tanDip(trkSeg.mom.Z() / xy_norm);
		  
		  trackEvent.set_loophelix_raderr(loopHelix.raderr);
		  trackEvent.set_loophelix_lamerr(loopHelix.lamerr);
		  trackEvent.set_loophelix_cxerr(loopHelix.cxerr);
		  trackEvent.set_loophelix_cyerr(loopHelix.cyerr);
		  trackEvent.set_loophelix_phi0err(loopHelix.phi0err);
		  trackEvent.set_loophelix_t0err(t0err);


		  float parent_pos_x = parent.pos.X();
		  float parent_pos_y = parent.pos.Y();
		  float parent_pos_z = parent.pos.Z();

		  /*

		  // find the cosmic parent closest to the location of the cosmic particle on the plane (if this is of interest)
		  // use that particle as the primary
		  // store the primary and plane positions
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
		      
		      
		      trackEvent.set_plane_primary_x(plane_primary_x.at(index));
		      trackEvent.set_plane_primary_y(plane_primary_y.at(index));
		      trackEvent.set_plane_primary_z(plane_primary_z.at(index));
		      
		      trackEvent.set_plane_pos_x(plane_pos_x.at(index));
		      trackEvent.set_plane_pos_y(plane_pos_y.at(index));
		      trackEvent.set_plane_pos_z(plane_pos_z.at(index));
		    }

		  */


		  if (!plane_primary_x.empty()) {
		    std::vector<std::pair<int, float>> distances(plane_primary_x.size());
		    
#pragma omp parallel for
		    for (size_t i = 0; i < plane_primary_x.size(); ++i) {
		      float radius = TMath::Sqrt(
						 TMath::Power(parent_pos_x - plane_primary_x[i], 2) +
						 TMath::Power(parent_pos_y - plane_primary_y[i], 2) +
						 TMath::Power(parent_pos_z - plane_primary_z[i], 2)
						 );
		      distances[i] = std::make_pair(i, radius);
		    }
		    
		    auto minIt = std::min_element(
						  distances.begin(),
						  distances.end(),
						  [](const std::pair<int, float>& a, const std::pair<int, float>& b) {
						    return a.second < b.second;
						  }
						  );
		    
		    size_t index = minIt->first;
		    trackEvent.set_plane_primary_x(plane_primary_x[index]);
		    trackEvent.set_plane_primary_y(plane_primary_y[index]);
		    trackEvent.set_plane_primary_z(plane_primary_z[index]);
		    
		  }
		  // these variables are used in the newer SU2025 cutset. 
		  if (track < trkmc_nstup.size()) trackEvent.set_trkmc_nstup(trkmc_nstup[track]);
		  if (track < trkmc_nstdown.size()) trackEvent.set_trkmc_nstdown(trkmc_nstdown[track]);
		  if (track < trkmc_nipaup.size()) trackEvent.set_trkmc_nipaup(trkmc_nipaup[track]);
		  if (track < trkmc_nipadown.size()) trackEvent.set_trkmc_nipadown(trkmc_nipadown[track]);
		  
		  if (track < trk_nstup.size()) trackEvent.set_trk_nstup(trk_nstup[track]);
		  if (track < trk_nstdown.size()) trackEvent.set_trk_nstdown(trk_nstdown[track]);
		  if (track < trk_nipaup.size()) trackEvent.set_trk_nipaup(trk_nipaup[track]);
		  if (track < trk_nipadown.size()) trackEvent.set_trk_nipadown(trk_nipadown[track]);
		  if (track < trk_opainter.size()) trackEvent.set_trk_opainter(trk_opainter[track] ? -2 : 0);
		  
		  if (debug) { std::cout << "Defines #14" << std::endl;}

		  #pragma omp critical
		  trackEvents.emplace_back(std::move(trackEvent));
		}
		}
	    }
	}
	}

    });
	
  return trackEvents;
  
}


std::vector<mu2e::TrackEvent> printSimInfo(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, int event_num, int event_subrun)
{

  bool debug = true;
  
  std::vector<mu2e::TrackEvent> trackEvents={};

  if (debug)
    {
      // can print for any events
      if ((event_num == 179399 && event_subrun == 9935) || (event_num == 24297 && event_subrun == 55948) || (event_num == 367451 && event_subrun == 4157))
	{
	  
	  std::cout << "print here" << std::endl;
	  std::cout << "============= particles in genealogy for event = " << event_num << " and subrun = " << event_subrun << " ================ " << std::endl;
	  

	  for (int index = 0; index < trkmcsim.size(); index++)
	    {

	      std::vector<mu2e::SimInfo> genealogy = trkmcsim.at(index);
	      
	      for (int particle_index = 0; particle_index < genealogy.size(); particle_index++)
		{
		  
		  std::cout << "============= particle with pdg = " << genealogy.at(particle_index).pdg << " and rank = " << genealogy.at(particle_index).rank << std::endl;
		  std::cout << "particle index = " << genealogy.at(particle_index).index << std::endl;
		  std::cout << "particle rank = " << genealogy.at(particle_index).rank << std::endl;
		  std::cout << "particle nhits = " << genealogy.at(particle_index).nhits << std::endl;
		  std::cout << "particle mom magnitude = " << genealogy.at(particle_index).mom.R() << std::endl;
		  std::cout << "particle end mom magnitude = " << genealogy.at(particle_index).endmom.R() << std::endl;
		}
	    }
	}
        
       }
	  
  
  return trackEvents;

}

/*
std::vector<float> convertRVecFloatToVector(ROOT::VecOps::RVec<Float_t> rvec)
{
  std::vector<float> vec = {};
 
  for (int i = 0; i < rvec.size(); i++)
    {
      vec.push_back(rvec.at(i));
    }
 

  return vec;
}

std::vector<int> convertRVecIntToVector(ROOT::VecOps::RVec<Int_t> rvec)
{
  std::vector<int> vec = {};
 
  for (int i = 0; i < rvec.size(); i++)
    {
      vec.push_back(rvec.at(i));
    }
 
  
  return vec;
}
*/
// need to place a filtrackEventr aftrackEventr to ensure size isn't 0.
/* // correct one
mu2e::SimInfo findTrackParent(const std::vector<mu2e::SimInfo>& genealogy, bool debug)
{
  
  int index_of_max_nhits = -1;
  int max_nhits = -1;
  
  for (int mc_index = 0; mc_index < genealogy.size(); mc_index++)
    {
      
      if (debug)
	{
	  std::cout << "mc index = " << mc_index << std::endl;
	  std::cout << "nhits = " << genealogy.at(mc_index).nhits << std::endl;
	  std::cout << "nhits = " << genealogy.at(mc_index).pdg << std::endl;
	}
      
      
      
      if (genealogy.at(mc_index).nhits > max_nhits)
	{
	  max_nhits = genealogy.at(mc_index).nhits;
	  index_of_max_nhits = mc_index;
	}
    }

  if (index_of_max_nhits >= 0) {
    return genealogy.at(index_of_max_nhits);
  } else {
    std::cerr << "DEBUG: index_of_max_nhits < 0" << std::endl;
    return mu2e::SimInfo();
  }
  
}
*/

/*
mu2e::SimInfo findTrackParent(std::vector<mu2e::SimInfo> genealogy)
{

  //trkmcsim.trkrel._rel==0
  
  int index_of_max_nhits = -1;
  int max_nhits = -1;
    
  for (int mc_index = 0; mc_index < genealogy.size(); mc_index++)
    {
      if (genealogy.at(mc_index).trkrel.relationship()==0) 
	{
	  index_of_max_nhits = mc_index;
	}
    }
      
  return genealogy.at(index_of_max_nhits);
  
}
*/

/*
int findTrackParentIndex(std::vector<mu2e::SimInfo> genealogy)
{

  int index_of_max_nhits = -1;
  int max_nhits = -1;

  for (int mc_index = 0; mc_index < genealogy.size(); mc_index++)
    {
      if (genealogy.at(mc_index).trkrel.relationship()==0)
        {
          index_of_max_nhits = mc_index;
        }
    }

  return index_of_max_nhits;

}
*/

/*
mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy)
{
  
  bool debug = false;
  
  if (debug)
    std::cout << "size geneaology = " << genealogy.size() << std::endl;
  
  int min_rank = 9999;
  int index = -1;
  

  std::sort(genealogy.begin(), genealogy.end(), [](const mu2e::SimInfo particle_a , const mu2e::SimInfo particle_b) {
    return particle_a.mom.R() > particle_b.mom.R();
  });

  //if (particles_rank_neg1.size() > 0)
  //return particles_rank_neg1.at(0);
  //else
  return genealogy.at(0);
}
*/
 
/*
std::vector<mu2e::TrackEvent> tracks_pass_upstream(const std::vector<mu2e::TrackEvent>& trackEvents)
{

  //debugPrintVectorVec(trackEvents, "trackEvents");

  std::vector<mu2e::TrackEvent> _trackEvents = {};

  for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
    {

      if(trackEvents.at(trackEvent).get_upstream() > -1)
	_trackEvents.push_back(trackEvents.at(trackEvent));
    }


  return _trackEvents;
}


*/

/*
std::vector<mu2e::TrackEvent>  tracks_pass_trkpid(const std::vector<mu2e::TrackEvent>& trackEvents, int requested_trkpid, float trkpid_cut)
{

  //debugPrintVectorVec(trackEvents, "trackEvents");
  
  std::vector<mu2e::TrackEvent> _trackEvents = {};

  int trkpid_cut_ = trkpid_cut;

  
  if (trkpid_cut_ == 0)
    {
      
      for (int trackEvent_index = 0; trackEvent_index < trackEvents.size(); trackEvent_index++)
	{
	  
	  int trkpid = trackEvents.at(trackEvent_index).get_trkpid();

	  bool hasTrkPID = false;
	  
	  
	  if (trkpid == requested_trkpid)// && trkpid.at(i) == trackEvents.at(trackEvent_index).get_sim_pdg_child())
	    {
	      hasTrkPID = true;
	    }
	  
	  if (hasTrkPID == true)
	    {
	      _trackEvents.push_back(trackEvents.at(trackEvent_index));
	    }

	}
    }

  else
    {
      for (int trackEvent_index = 0; trackEvent_index < trackEvents.size(); trackEvent_index++)
        {
	  _trackEvents.push_back(trackEvents.at(trackEvent_index));
	}
    }


  return _trackEvents;

}
*/

	      
mu2e::CrvHitInfoReco find_trigger_crvcoinc(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time)
{
  
  tbb::parallel_sort(crvcoincs.begin(), crvcoincs.end(),[trkfit_time](mu2e::CrvHitInfoReco crvcoinc_a, mu2e::CrvHitInfoReco crvcoinc_b)
 {
    return TMath::Abs((trkfit_time - crvcoinc_a.time) - 48.2) < TMath::Abs((trkfit_time - crvcoinc_b.time) - 48.2);
  });

 
    return crvcoincs.at(0);
}



float set_crv_min_dT(mu2e::TrackEvent trackEvent0, std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time)
{

  tbb::parallel_sort(crvcoincs.begin(), crvcoincs.end(),[trkfit_time](mu2e::CrvHitInfoReco crvcoinc_a, mu2e::CrvHitInfoReco crvcoinc_b)
 {
    return TMath::Abs((trkfit_time - crvcoinc_a.time) - 48.2) < TMath::Abs((trkfit_time - crvcoinc_b.time) - 48.2);
  });

  mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(0);
  float min_dT = trkfit_time - crvcoincs.at(0).time;

  trackEvent0.set_min_dT(min_dT);

  return min_dT;
  
}



mu2e::CrvHitInfoReco min_dT_coincidence_sort(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time)
{

  tbb::parallel_sort(crvcoincs.begin(), crvcoincs.end(),[trkfit_time](mu2e::CrvHitInfoReco crvcoinc_a, mu2e::CrvHitInfoReco crvcoinc_b)
    {
      return TMath::Abs(trkfit_time - crvcoinc_a.time) < TMath::Abs(trkfit_time - crvcoinc_b.time);
    });
  
  return crvcoincs.at(0);
  
  
}



mu2e::CrvHitInfoReco trigger_coincidence_sort(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time)
{

  tbb::parallel_sort(crvcoincs.begin(), crvcoincs.end(),[trkfit_time](mu2e::CrvHitInfoReco crvcoinc_a, mu2e::CrvHitInfoReco crvcoinc_b)
  {
    // 48.2 ns set as peak 
    return TMath::Abs(trkfit_time - crvcoinc_a.time - 48.2) < TMath::Abs(trkfit_time - crvcoinc_b.time - 48.2);

  });
  
  return crvcoincs.at(0);
  

}



mu2e::CrvHitInfoReco ymax_coincidence_sort(std::vector<mu2e::CrvHitInfoReco> crvcoincs)
{

  tbb::parallel_sort(crvcoincs.begin(), crvcoincs.end(),[](mu2e::CrvHitInfoReco crvcoinc_a, mu2e::CrvHitInfoReco crvcoinc_b){
    return crvcoinc_a.pos.Y() > crvcoinc_b.pos.Y();
  });
  
  return crvcoincs.at(0);


}



float set_crv_absolute_min_dT(mu2e::TrackEvent trackEvent0, std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time)
{

  tbb::parallel_sort(crvcoincs.begin(), crvcoincs.end(),[trkfit_time](mu2e::CrvHitInfoReco crvcoinc_a, mu2e::CrvHitInfoReco crvcoinc_b)
 {
    return TMath::Abs((trkfit_time - crvcoinc_a.time)) < TMath::Abs((trkfit_time - crvcoinc_b.time));
  });

  mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(0);
  float min_dT = trkfit_time - crvcoincs.at(0).time;

  trackEvent0.set_absolute_min_dT(min_dT);

  return min_dT;

}


/*
bool pass_sector_crv_time_cut(mu2e::CrvHitInfoReco crvcoinc, float trkfit_time)
{
  bool passCRV = true;
  float min_dT = trkfit_time - crvcoinc.time;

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
              if (min_dT > 22 && min_dT < 74)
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

  return passCRV;
      
}
*/
/*
bool track_pass_time_crv(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time, mu2e::TrackEvent trackEvent0)
{

  std::sort(crvcoincs.begin(), crvcoincs.end(),[trkfit_time](mu2e::CrvHitInfoReco crvcoinc_a, mu2e::CrvHitInfoReco crvcoinc_b) {
    return TMath::Abs((trkfit_time - crvcoinc_a.time) - 48.2) < TMath::Abs((trkfit_time - crvcoinc_b.time) - 48.2);
  });


  float min_dT = -1;

  if (crvcoincs.size() == 0)
    return true;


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
	}//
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
      
    }//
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
	}//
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
    }//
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
      }//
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
    }//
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

/*
bool coinc_pass_crv_start_end_time_cut(mu2e::CrvHitInfoReco crvcoinc)
{
  bool pass = false;
  if (crvcoinc.timeStart > 420 && crvcoinc.timeEnd < 1700)
    {
      pass = true;
    }

  return pass;
}
*/

/*
bool coinc_pass_crv_quality_cut(mu2e::CrvHitInfoReco crvcoinc)
{
  bool pass = false;

  if (crvcoinc.PEs/crvcoinc.nHits > 25 && crvcoinc.timeEnd - crvcoinc.timeStart < 175 && crvcoinc.nHits >=15)
    {
      pass = true;
    }

  return pass;
}

bool track_pass_all_crv_cut(std::vector<mu2e::CrvHitInfoReco> crvcoincs)
{

  int num_passCoincCuts = 0;

  for (int i = 0; i < crvcoincs.size(); i++)
    {

      mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(i);
      if (coinc_pass_crv_quality_cut(crvcoinc) == true)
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
      if (coinc_pass_crv_start_end_time_cut(crvcoinc) == true)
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
  

  
*/

float findCRVPEThresholdCompare(mu2e::CrvHitInfoReco crvcoinc)
{

  float PE_threshold_compare = -1;

  float PEsInSide0[4] = {0,0,0,0};
  float PEsInSide1[4] = {0,0,0,0};
  
  for (int i_side = 0; i_side < mu2e::CRVId::nSidesPerBar; i_side++)
    {
      
      for (int i_layer = 0; i_layer < mu2e::CRVId::nLayers; i_layer++)
	{
	  
	  // Calculate layer/side index		\
          
	  int layerSideIndex = i_layer * mu2e::CRVId::nSidesPerBar + i_side;
	  // Get sidePEsPerLayer		\
          
	  float sidePEsPerLayer = crvcoinc.sidePEsPerLayer[layerSideIndex];
	  
	  if(i_side==0)
	    {
	      PEsInSide0[i_layer] = sidePEsPerLayer;
	    }
	  else
	    {
	      PEsInSide1[i_layer] = sidePEsPerLayer;
	    }
	  
	  // Get PEsPerLayer                                                                                    
	  float PEsPerLayer = crvcoinc.PEsPerLayer[i_layer];
	}
    }
  
  int n0 = sizeof(PEsInSide0) / sizeof(PEsInSide0[0]);
  int n1 = sizeof(PEsInSide1) / sizeof(PEsInSide1[0]);
  
  std::sort(PEsInSide0, PEsInSide0 + n0);
  std::sort(PEsInSide1, PEsInSide1 + n1);
  
  /////////////////////////////////////                                                                         
  
  int sectorType = crvcoinc.sectorType;
			

  if (sectorType == 1 || sectorType == 2 || sectorType == 9)
    {
      PE_threshold_compare = std::max(PEsInSide0[1],PEsInSide1[1]);
    }
  else if (sectorType == 3)
    {
      if (crvcoinc.pos.Z() > -12351.1 && crvcoinc.pos.Z() < -9867.1)
	{
	  PE_threshold_compare = std::max(PEsInSide0[0],PEsInSide1[0]);
	}
      else
	{
	  PE_threshold_compare = std::max(PEsInSide0[1],PEsInSide1[1]);
	}
    }
  else
    {
      PE_threshold_compare = std::max(PEsInSide0[0],PEsInSide1[0]);
    }

  return PE_threshold_compare;
}
