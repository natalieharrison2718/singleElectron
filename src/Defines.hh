#ifndef DEFINES_HH
#define DEFINES_HH

/*
  Defines.hh
  Cleaner header corresponding to Defines.cc

  Purpose:
    Declarations of utility functions used by the singleElectron analysis pipeline,
    including construction of TrackEvent objects from per-track and MC inputs and
    simple filter helpers.

  Author: Natalie Harrison
  Date: 2025-12-01
*/

#include <vector>
#include <cstdint>
#include <ROOT/RVec.hxx>
#include <TLorentzVector.h>
#include <ROOT/RVec.hxx>
#include "MCRelationship.hh"
#include "RootVectors.hh"
#include "TrackEvent.hh"

// Define the DEBUG_MODE macro only if you want debug statements enabled                                                 
#define DEBUG_MODE

#ifdef DEBUG_MODE
    #define DEBUG(msg) std::cerr << "[DEBUG] " << msg << std::endl
#else
    #define DEBUG(msg)  // Empty -- debug statements get compiled out                                                    
#endif



// Forward declarations for mu2e types used in signatures.
// Prefer forward declarations here to avoid heavy includes in every translation unit.
namespace mu2e {
  struct SimInfo;
  struct SurfaceStepInfo;
  struct TrkSegInfo;
  struct LoopHelixInfo;
  struct CrvHitInfoReco;
  struct CrvHitInfoMC;
  class TrackEvent;
}

// Helper function to print out vector size and contents for debugging                                                              
template <typename T>
inline void debugPrintVectorVec(const std::vector<T>& vec, const std::string& name) {
    std::cout << "DEBUG: vector '" << name << "' size = " << vec.size() << std::endl;
}

inline void debugPrintVectorFloat(ROOT::VecOps::RVec<Float_t> vec, const std::string& name) {
    std::cout << "DEBUG: vector '" << name << "' size = " << vec.size() << std::endl;
}

inline void debugPrintVectorInt(ROOT::VecOps::RVec<Int_t> vec, const std::string& name) {
    std::cout << "DEBUG: vector '" << name << "' size = " << vec.size() << std::endl;
}



// Build a vector of TrackEvent objects for an event.
// Inputs are passed by const reference to avoid unnecessary copies.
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
    const ROOT::VecOps::RVec<Bool_t>& trk_opainter);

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
    const ROOT::VecOps::RVec<Bool_t>& trk_opainter,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_x, const ROOT::VecOps::RVec<Float_t>& plane_primary_y, const ROOT::VecOps::RVec<Float_t>& plane_primary_z, const ROOT::VecOps::RVec<Float_t>& plane_pos_x, const ROOT::VecOps::RVec<Float_t>& plane_pos_y, const ROOT::VecOps::RVec<Float_t>& plane_pos_z
);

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
    const ROOT::VecOps::RVec<Bool_t>& trk_opainter, const ROOT::VecOps::RVec<Float_t>& plane_primary_x, const ROOT::VecOps::RVec<Float_t>& plane_primary_y, const ROOT::VecOps::RVec<Float_t>& plane_primary_z, const ROOT::VecOps::RVec<Float_t>& plane_pos_x, const ROOT::VecOps::RVec<Float_t>& plane_pos_y, const ROOT::VecOps::RVec<Float_t>& plane_pos_z);


float findCRVPEThresholdCompare(mu2e::CrvHitInfoReco crvcoinc);

// Debug helper to print MC genealogy for selected events (keeps signature from original code).
std::vector<mu2e::TrackEvent> printSimInfo(
    const std::vector<std::vector<mu2e::SimInfo>>& simInfo,
    int eventnum,
    int event_subrun
);

// Find the SimInfo entry considered the "primary" parent (largest momentum)
// Accepts genealogy by value in original code; returning SimInfo by value.
inline mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy)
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



// Find the SimInfo that best corresponds to the reconstructed track (e.g. max nhits).                                    
// Accepts genealogy by const reference and optional debug flag (default false).                                                  
inline mu2e::SimInfo findTrackParent(const std::vector<mu2e::SimInfo>& genealogy, bool debug = false)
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
    return mu2e::SimInfo();
  }
}
  
// Find index of track parent in genealogy (kept for compatibility)
//int findTrackParentIndex(const std::vector<mu2e::SimInfo>& genealogy);

// Simple filter helpers that operate on vectors of TrackEvent.
// Accept inputs by const reference and return a new vector of TrackEvent.
inline std::vector<mu2e::TrackEvent> tracks_pass_upstream(const std::vector<mu2e::TrackEvent>& trackEvents)
{
  std::vector<mu2e::TrackEvent> _trackEvents = {};

    for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++) {
        if (trackEvents.at(trackEvent).get_upstream() > -1)
            _trackEvents.push_back(trackEvents.at(trackEvent));
    }

    return _trackEvents;
}
  
inline std::vector<mu2e::TrackEvent> tracks_pass_trkpid(const std::vector<mu2e::TrackEvent>& trackEvents,
                                                 int requested_trkpid,
                                                 float trkpid_cut)
{

  std::vector<mu2e::TrackEvent> _trackEvents = {};

    int trkpid_cut_ = trkpid_cut;

    if (trkpid_cut_ == 0) {
        for (int trackEvent_index = 0; trackEvent_index < trackEvents.size(); trackEvent_index++) {
            int trkpid = trackEvents.at(trackEvent_index).get_trkpid();

            bool hasTrkPID = false;
            if (trkpid == requested_trkpid) {
                hasTrkPID = true;
            }

            if (hasTrkPID == true) {
                _trackEvents.push_back(trackEvents.at(trackEvent_index));
            }
        }
    } else {
        for (int trackEvent_index = 0; trackEvent_index < trackEvents.size(); trackEvent_index++) {
            _trackEvents.push_back(trackEvents.at(trackEvent_index));
        }
    }

    return _trackEvents;
}
  
  
  
inline bool coinc_pass_crv_quality_cut(mu2e::CrvHitInfoReco crvcoinc)
{
  bool pass = false;

  if (crvcoinc.PEs > 336 && crvcoinc.PEs/crvcoinc.nHits > 21 && crvcoinc.timeEnd - crvcoinc.timeStart < 66 && crvcoinc.timeEnd - crvcoinc.timeStart > 0 && crvcoinc.nHits >=6)
    {
      pass = true;
    }

  return pass;
}

inline bool coinc_pass_crv_quality_cut_aw(mu2e::CrvHitInfoReco crvcoinc)
{
  bool pass = false;

  if (crvcoinc.PEs/crvcoinc.nHits > 25 && crvcoinc.timeEnd - crvcoinc.timeStart < 175 && crvcoinc.timeEnd - crvcoinc.timeStart > 0 && crvcoinc.nHits >=15)
    {
      pass = true;
    }

  return pass;
}

inline bool coinc_pass_crv_start_end_time_cut(mu2e::CrvHitInfoReco crvcoinc)
{
  bool pass = false;
  if (crvcoinc.timeStart > 420 && crvcoinc.timeEnd < 1700)
    {
      pass = true;
    }

  return pass;
}


inline bool track_pass_all_crv_cut(std::vector<mu2e::CrvHitInfoReco> crvcoincs)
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
  
mu2e::CrvHitInfoReco find_trigger_crvcoinc(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time);
float set_crv_min_dT(mu2e::TrackEvent trackEvent0, std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time);
float set_crv_absolute_min_dT(mu2e::TrackEvent trackEvent0, std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco min_dT_coincidence_sort(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco trigger_coincidence_sort(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco ymax_coincidence_sort(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time);


  


//std::vector<int> filterElectronTracks(const ROOT::VecOps::RVec<int>& track_pdgs);


inline bool pass_sector_crv_time_cut(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time)
{

  // cuts derived from MDC2020-000 data. 
  float min_dT_T_below0_before_ST = 24;
  float max_dT_T_below0_before_ST = 92;
  float	min_dT_T3_below0_before_ST = 24;
  float max_dT_T3_below0_before_ST = 82;
  float	min_dT_R_below0_before_ST = 34;
  float max_dT_R_below0_before_ST = 60;
  float	min_dT_L_below0_before_ST = 34;
  float max_dT_L_below0_before_ST = 62;
  float	min_dT_EU_below0_before_ST = 34;
  float max_dT_EU_below0_before_ST = 54;
  float min_dT_DC_below0_before_ST = -9999; // don't cut on this
  float max_dT_DC_below0_before_ST = -9999;

  float min_dT_T_above0_before_ST = 36;
  float max_dT_T_above0_before_ST = 74;
  float min_dT_T3_above0_before_ST = 36;
  float max_dT_T3_above0_before_ST = 74;
  float min_dT_R_above0_before_ST = 26;
  float max_dT_R_above0_before_ST = 74;
  float min_dT_L_above0_before_ST = 38;
  float max_dT_L_above0_before_ST = 56;
  float min_dT_EU_above0_before_ST = 50;
  float max_dT_EU_above0_before_ST = 66;
  float min_dT_DC_above0_before_ST = -9999; // don't cut on this, not relevant in thisi region anyway
  float max_dT_DC_above0_before_ST = -9999;


  float min_dT_T_below0_in_between = 6;
  float max_dT_T_below0_in_between = 134;
  float min_dT_T3_below0_in_between = 20; // shouldn't be relevant? but some trigger coincidences with sector number indicating T3 have z positions here? 
  float max_dT_T3_below0_in_between = 82;
  float min_dT_R_below0_in_between = 14;
  float max_dT_R_below0_in_between = 124;
  float min_dT_L_below0_in_between = 8;
  float max_dT_L_below0_in_between = 92;
  float min_dT_EU_below0_in_between = -9999;// don't cut on E, U, C, D, not relevant in this region. 
  float max_dT_EU_below0_in_between = -9999;
  float min_dT_DC_below0_in_between = -9999;
  float max_dT_DC_below0_in_between = -9999;

  float min_dT_T_above0_in_between = 8; 
  float max_dT_T_above0_in_between = 118;
  float min_dT_T3_above0_in_between = 26; // same as above comment
  float max_dT_T3_above0_in_between = 92;
  float min_dT_R_above0_in_between = 8;
  float max_dT_R_above0_in_between = 146;
  float min_dT_L_above0_in_between = 18;
  float max_dT_L_above0_in_between = 114;
  float min_dT_EU_above0_in_between = -9999;
  float max_dT_EU_above0_in_between = -9999;
  float min_dT_DC_above0_in_between = -9999;


  float min_dT_T_below0_after_tracker = 20;
  float max_dT_T_below0_after_tracker = 162;
  float min_dT_T3_below0_after_tracker = -9999; // not relevant here
  float max_dT_T3_below0_after_tracker = -9999;
  float min_dT_R_below0_after_tracker = 80;
  float max_dT_R_below0_after_tracker = 146;
  float min_dT_L_below0_after_tracker = 34;
  float max_dT_L_below0_after_tracker = 62;
  float min_dT_EU_below0_after_tracker = -9999;
  float max_dT_EU_below0_after_tracker = -9999;
  float min_dT_DC_below0_after_tracker = 76;
  float max_dT_DC_below0_after_tracker = 126;

  float min_dT_T_above0_after_tracker = 16;
  float max_dT_T_above0_after_tracker = 148;
  float min_dT_T3_above0_after_tracker = -9999;
  float max_dT_T3_above0_after_tracker = -9999;
  float min_dT_R_above0_after_tracker = 80;
  float max_dT_R_above0_after_tracker = 146;
  float min_dT_L_above0_after_tracker = 96;
  float max_dT_L_above0_after_tracker = 114;
  float min_dT_EU_above0_after_tracker = -9999;
  float max_dT_EU_above0_after_tracker = -9999;
  float min_dT_DC_above0_after_tracker = 76;
  float max_dT_DC_above0_after_tracker = 162;

  float buffer = 5;

  
  bool passCRV = true;


  for (int coinc_index = 0; coinc_index < crvcoincs.size(); coinc_index++)
    {

  mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(coinc_index);

   float min_dT = trkfit_time - crvcoinc.time;
  
  if (crvcoinc.sectorType == 3)
    {
      if (crvcoinc.angle < 0)
        {
          if (crvcoinc.pos.Z() < -5727.1)
            {
              // for all of T modules: MDC2020aw cuts: if (min_dT > 15 && min_dT < 96)
	      // T3 module only
	      if (crvcoinc.pos.Z() > -8211.1)
		{
		  if (min_dT > min_dT_T3_below0_before_ST - buffer && min_dT < max_dT_T3_below0_before_ST + buffer)
		    {
		      passCRV = false;
		      
		    }
		}
	      else
		{
		  if (min_dT > min_dT_T_below0_before_ST - buffer && min_dT < max_dT_T_below0_before_ST + buffer)
		    {
		      passCRV = false;
		    }
		}
            }
          else if (crvcoinc.pos.Z() >= - 5727.1 && crvcoinc.pos.Z() < 1500)
            {
              // MDC2020aw T cut: if (min_dT > 6 && min_dT < 133)
	      if (min_dT > min_dT_T_below0_in_between - buffer && min_dT < max_dT_T_below0_in_between + buffer)
		{
                  passCRV = false;
                }
            }
          else if (crvcoinc.pos.Z() > 1500)
            {
              // MDC2020aw T cut: if(min_dT > 6 && min_dT < 196)
	      if (min_dT > min_dT_T_below0_after_tracker - buffer && min_dT < max_dT_T_below0_after_tracker + buffer)
		{
                  passCRV = false;
                }
            }
        }
      else
        {
          if (crvcoinc.pos.Z() < -5727.1)
            {
              // MDC2020aw T cut: if (min_dT > 22 && min_dT < 74)
	      if (min_dT > min_dT_T3_above0_before_ST - buffer && min_dT < max_dT_T3_above0_before_ST + buffer)
		{
                  passCRV = false;
                }
            }
          else if (crvcoinc.pos.Z() >= - 5727.1 && crvcoinc.pos.Z() < 1500)
            {
              // MDC2020aw T cut: if (min_dT > 8 && min_dT < 134)
	      if (min_dT > min_dT_T_above0_in_between - buffer && min_dT < max_dT_T_above0_in_between + buffer)
		{
                  passCRV = false;
                }
            }
          else if (crvcoinc.pos.Z() > 1500)
            {
              // MDC2020aw T cut: if (min_dT > 6 && min_dT < 220)
	      if (min_dT > min_dT_T_above0_after_tracker - buffer && min_dT < max_dT_T_above0_after_tracker + buffer)
		{
                  passCRV = false;
                }
            }
	  }

    }
   else if (crvcoinc.sectorType == 1)
    {
      if (crvcoinc.angle < 0)
        {
          if (crvcoinc.pos.Z() < -6300)
            {
	      // MDC2020aw R cut: if (min_dT > 20 && min_dT < 94)
	      if (min_dT > min_dT_R_below0_before_ST - buffer && min_dT < max_dT_R_below0_before_ST + buffer)
		{
                  passCRV = false;
                }
            }
          else if (crvcoinc.pos.Z() > -6300 && crvcoinc.pos.Z() < 1500)
            {
	      if (min_dT > min_dT_R_below0_in_between - buffer && min_dT < max_dT_R_below0_in_between + buffer)
              // MDC2020aw R cut: if (min_dT > 5 && min_dT < 110)
                {
                  passCRV = false;
                }
            }
	  else if (crvcoinc.pos.Z() > 1500)
            {
	      if (min_dT > min_dT_R_below0_after_tracker - buffer && min_dT < max_dT_R_below0_after_tracker + buffer)
              // MDC2020aw cut: : if (min_dT > 5 && min_dT < 150)
                {
                  passCRV = false;
                }
            }
        }
      else
        {
          if (crvcoinc.pos.Z() < -6300)
            {
	      if (min_dT > min_dT_R_above0_before_ST - buffer && min_dT < max_dT_R_above0_before_ST + buffer)
              // MDC2020aw R cut: if (min_dT > 14 && min_dT < 90)
                {
                  passCRV = false;
                }
            }
          else if (crvcoinc.pos.Z() >= -6300 && crvcoinc.pos.Z() < 1500)
            {
	      if (min_dT > min_dT_R_above0_in_between - buffer && min_dT < max_dT_R_above0_in_between + buffer)
              // MDC2020aw R cut: if (min_dT > -5 && min_dT < 131)
                {
                  passCRV = false;
                }
            }
          else if (crvcoinc.pos.Z() >= 1500)
            {
	      if (min_dT > min_dT_R_above0_after_tracker - buffer && min_dT < max_dT_R_above0_after_tracker + buffer)
	      // MDC2020aw R cut:              if (min_dT > -5 && min_dT < 150)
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
	    if (min_dT > min_dT_L_below0_before_ST - buffer && min_dT < max_dT_L_below0_before_ST + buffer)
            // MDC2020aw L cut: if (min_dT > 20 && min_dT < 75)
              {
                passCRV = false;
              }
          }
        else if (crvcoinc.pos.Z() >= -6300 && crvcoinc.pos.Z() < 1500)
          {
	    if (min_dT > min_dT_L_below0_in_between - buffer && min_dT < max_dT_L_below0_in_between + buffer)
            // MDC2020aw L cut: if (min_dT > 8 && min_dT < 110)
              {
                passCRV = false;
              }
          }
	else if (crvcoinc.pos.Z() > 1500)
          {
	    if (min_dT > min_dT_L_below0_after_tracker - buffer && min_dT < max_dT_L_below0_after_tracker + buffer)
            // MDC2020aw L cuts; if (min_dT > 8 && min_dT < 146)
              {
               	passCRV = false;
              }
          }
      }
    else
      {
        if (crvcoinc.pos.Z() < -6300)
          {
	    if (min_dT > min_dT_L_above0_before_ST - buffer && min_dT < max_dT_L_above0_before_ST + buffer)
            // MDC2020aw L cuts: if (min_dT > 35 && min_dT < 65)
              {
                passCRV = false;
              }
          }
	else if (crvcoinc.pos.Z() > -6300 && crvcoinc.pos.Z() < 1500)
	  {
	    // no cut in MDC2020aw here, was merged with > 1500
	    if (min_dT > min_dT_L_above0_in_between - buffer && min_dT < max_dT_L_above0_in_between + buffer)
	      {
		passCRV = false;
	      }
	  }
	else
          {
	    if (min_dT > min_dT_L_above0_after_tracker - buffer && min_dT < max_dT_L_above0_after_tracker + buffer)
            // MDC2020aw L cuts: if (min_dT > 18 && min_dT < 122)
              {
                passCRV = false;
              }
          }
      }
  else if (crvcoinc.sectorType ==4 || crvcoinc.sectorType == 5)
    {
      if (crvcoinc.pos.Z() < -5727.1)
	{
	  if (crvcoinc.angle < 0)
	    {
	      if (min_dT > min_dT_EU_below0_before_ST - buffer && min_dT < max_dT_EU_below0_before_ST + buffer)
		{
		  passCRV = false;
		}
	    }
	  else
	    {
	      if (min_dT > min_dT_EU_above0_before_ST - buffer && min_dT < max_dT_EU_above0_before_ST + buffer)
		{
		  passCRV = false;
		}
	    }
	}
    }
  else if (crvcoinc.sectorType == 6 || crvcoinc.sectorType == 9)
    {
      if (crvcoinc.angle < 0)
	{
	  if (min_dT > min_dT_DC_below0_after_tracker - buffer && min_dT < max_dT_DC_below0_after_tracker + buffer)
	    {
	      passCRV = false;
	    }
	}
      else
	{
	  if (min_dT > min_dT_DC_above0_after_tracker - buffer && min_dT < max_dT_DC_above0_after_tracker + buffer)
	    {
	      passCRV = false;
	    }
	}
      
    }
  

    }

  return passCRV;
  
}

// it was found in a plot of the minimum dT in all events passing selection criteria that most or all events fell
// between 0 and 150 ns. Requiring at least one coincidence in each event has a dT between 0 < dT < 150 ns should
// cover all vetoable events. 
inline bool pass_sector_crv_time_cut_standard(std::vector<mu2e::CrvHitInfoReco> crvcoincs, float trkfit_time)
{

  bool passCRV = true;				


  
  
  float min_dT_cut = 0;
  float max_dT_cut = 150;

  for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++)
    {
      float dT = trkfit_time - crvcoincs.at(crvcoinc_index).time;
      if (dT > min_dT_cut && dT < max_dT_cut)
	{
	  passCRV = true;
	}
    }

  return passCRV;

}
  
#endif // DEFINES_HH
