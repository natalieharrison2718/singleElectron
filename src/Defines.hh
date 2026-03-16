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
#include <cmath>
#include <algorithm>
#include <ROOT/RVec.hxx>
#include <TLorentzVector.h>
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

inline void debugPrintVectorFloat(const ROOT::VecOps::RVec<Float_t>& vec, const std::string& name) {
    std::cout << "DEBUG: vector '" << name << "' size = " << vec.size() << std::endl;
}

inline void debugPrintVectorInt(const ROOT::VecOps::RVec<Int_t>& vec, const std::string& name) {
    std::cout << "DEBUG: vector '" << name << "' size = " << vec.size() << std::endl;
}
/*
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
*/


// Build a vector of TrackEvent objects for an event.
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
    const ROOT::VecOps::RVec<Float_t>& plane_primary_x, 
    const ROOT::VecOps::RVec<Float_t>& plane_primary_y, 
    const ROOT::VecOps::RVec<Float_t>& plane_primary_z, 
    const ROOT::VecOps::RVec<Float_t>& plane_pos_x, 
    const ROOT::VecOps::RVec<Float_t>& plane_pos_y, 
    const ROOT::VecOps::RVec<Float_t>& plane_pos_z
);

// Debug helper to print MC genealogy for selected events
std::vector<mu2e::TrackEvent> printSimInfo(
    const std::vector<std::vector<mu2e::SimInfo>>& simInfo,
    int eventnum,
    int event_subrun
);

// CRV functions - all optimized with const references and std math
mu2e::CrvHitInfoReco find_trigger_crvcoinc(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
float set_crv_min_dT(mu2e::TrackEvent& trackEvent0, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
float set_crv_absolute_min_dT(mu2e::TrackEvent& trackEvent0, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco min_dT_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco trigger_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco ymax_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs);
float findCRVPEThresholdCompare(const mu2e::CrvHitInfoReco& crvcoinc);

std::map<std::array<float, 4>, std::array<float, 4>> find_PEsPerLayer(mu2e::CrvHitInfoReco crvcoinc);


// OPTIMIZED: Find primary parent using max_element (no sort, no copy)
inline mu2e::SimInfo findPrimaryParent(const std::vector<mu2e::SimInfo>& genealogy)
{
    if (genealogy.empty()) {
        return mu2e::SimInfo();
    }

    auto it = std::max_element(genealogy.begin(), genealogy.end(),
        [](const mu2e::SimInfo& a, const mu2e::SimInfo& b) {
            return a.mom.R() < b.mom.R();
        });

    return *it;
}

// OPTIMIZED: Find track parent using max_element (no sort, no copy)
inline mu2e::SimInfo findTrackParent(const std::vector<mu2e::SimInfo>& genealogy, bool debug = false)
{
    if (genealogy.empty()) {
        return mu2e::SimInfo();
    }

    auto it = std::max_element(genealogy.begin(), genealogy.end(),
        [debug](const mu2e::SimInfo& a, const mu2e::SimInfo& b) {
            if (debug) {
                std::cout << "comparing nhits: " << a.nhits << " vs " << b.nhits << std::endl;
            }
            return a.nhits < b.nhits;
        });

    if (debug && it != genealogy.end()) {
        std::cout << "max nhits = " << it->nhits << ", pdg = " << it->pdg << std::endl;
    }

    return *it;
}

// OPTIMIZED: Filter upstream tracks - single scan, early return
inline std::vector<mu2e::TrackEvent> tracks_pass_upstream(const std::vector<mu2e::TrackEvent>& trackEvents)
{
    // Check if any track is upstream
    for (const auto& trackEvent : trackEvents) {
        if (trackEvent.get_upstream() < 0) {  // upstream is -1
            return {}; // Return empty vector if any upstream found
        }
    }
    
    return trackEvents; // All tracks are downstream
}

// OPTIMIZED: Simplified logic with early return
inline std::vector<mu2e::TrackEvent> tracks_pass_trkpid(
    const std::vector<mu2e::TrackEvent>& trackEvents,
    int requested_trkpid,
    float trkpid_cut)
{
    // If trkpid_cut is non-zero, return all events
    if (trkpid_cut != 0.0f) {
        return trackEvents;
    }

    std::vector<mu2e::TrackEvent> filtered;
    filtered.reserve(trackEvents.size());
    
    for (const auto& trackEvent : trackEvents) {
        if (trackEvent.get_trkpid() == requested_trkpid) {
            filtered.push_back(trackEvent);
        }
    }

    return filtered;
}

// CRV quality cuts - inlined and optimized
inline bool coinc_pass_crv_quality_cut(const mu2e::CrvHitInfoReco& crvcoinc)
{
    return (crvcoinc.PEs > 336.0f && 
            crvcoinc.PEs / crvcoinc.nHits > 21.0f && 
            crvcoinc.timeEnd - crvcoinc.timeStart < 66.0f && 
            crvcoinc.timeEnd > crvcoinc.timeStart && 
            crvcoinc.nHits >= 6);
}

inline bool coinc_pass_crv_quality_cut2(const mu2e::CrvHitInfoReco& crvcoinc)
{
    return (crvcoinc.PEs / crvcoinc.nHits > 16.0f &&
            crvcoinc.timeEnd - crvcoinc.timeStart < 66.0f &&
            crvcoinc.timeEnd > crvcoinc.timeStart &&
            crvcoinc.nHits >= 6);
}

inline bool coinc_pass_crv_quality_cut_aw(const mu2e::CrvHitInfoReco& crvcoinc)
{
    return (crvcoinc.PEs / crvcoinc.nHits > 25.0f && 
            crvcoinc.timeEnd - crvcoinc.timeStart < 175.0f && 
            crvcoinc.timeEnd > crvcoinc.timeStart && 
            crvcoinc.nHits >= 15);
}

inline bool coinc_pass_crv_start_end_time_cut(const mu2e::CrvHitInfoReco& crvcoinc)
{
  //    return (crvcoinc.timeStart > 420.0f && crvcoinc.timeEnd < 1700.0f);
  return (crvcoinc.timeStart < 1680.0f);
}

inline bool all_coinc_pass_crv_start_end_time_cut(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs)
{

  for (const auto& crvcoinc: crvcoincs) {

    if (!coinc_pass_crv_start_end_time_cut(crvcoinc)){
      return false;
    }
  }

  return true;
}

// OPTIMIZED: Single loop, early exit on failure
inline bool track_pass_all_crv_cut(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs)
{
    for (const auto& crvcoinc : crvcoincs) {
        if (!coinc_pass_crv_quality_cut(crvcoinc) || 
            !coinc_pass_crv_start_end_time_cut(crvcoinc)) {
            return false;
        }
    }
    return true;
}

inline bool coinc_pass_sector_crv_time_cut(mu2e::CrvHitInfoReco& crvcoinc, float trkfit_time)
{
  constexpr float buffer = 5.0f;
  bool passCRV = true;


  float min_dT = trkfit_time - crvcoinc.time;
  float z = crvcoinc.pos.Z();
  int sectorType = crvcoinc.sectorType;
  bool neg_angle = crvcoinc.angle < 0;
  
  // Determine z-region
  int region;
  if (sectorType == 3) {
    region = (z < -5727.1f) ? 0 : (z < 1500.0f) ? 1 : 2;
  } else if (sectorType == 1 || sectorType == 2) {
    region = (z < -6300.0f) ? 0 : (z < 1500.0f) ? 1 : 2;
  } else if (sectorType == 4 || sectorType == 5) {
    region = (z < -5727.1f) ? 0 : 1;
  } else {
    region = 2;
  }
  
  // Define cuts based on sector type, region, and angle
  float min_cut = -9999.0f, max_cut = -9999.0f;
  
  if (sectorType == 3) { // T sectors
    if (region == 0) { // BEFORE_ST
      if (neg_angle) {
	min_cut = (z > -8211.1f) ? -2.0f : 12.0f;
	max_cut = (z > -8211.1f) ? 100.0f : 102.0f;
      } else {
	min_cut = 0.0f;
	max_cut = 94.0f;
      }
    } else if (region == 1) { // IN_BETWEEN
      min_cut = neg_angle ? -10.0f : 8.0f;
      max_cut = neg_angle ? 134.0f : 118.0f;
    } else { // AFTER_TRACKER (region == 2)
      min_cut = 16.0f;
      max_cut = neg_angle ? 162.0f : 148.0f;
    }
    } else if (sectorType == 1) { // R sector
    if (region == 0) { // BEFORE_ST
      min_cut = neg_angle ? 8.0f : 24.0f;
      max_cut = neg_angle ? 92.0f : 74.0f;
    } else if (region == 1) { // IN_BETWEEN
      min_cut = neg_angle ? 14.0f : 6.0f;
        max_cut = neg_angle ? 124.0f : 146.0f;
    } else { // AFTER_TRACKER (region == 2)
      min_cut = neg_angle ? 44.0f : 80.0f;
      max_cut = 146.0f;
    }
    } else if (sectorType == 2) { // L sector
    if (region == 0) { // BEFORE_ST
      min_cut = neg_angle ? 28.0f : 8.0f;
      max_cut = neg_angle ? 70.0f : 58.0f;
    } else if (region == 1) { // IN_BETWEEN
      min_cut = neg_angle ? 8.0f : 10.0f;
      max_cut = neg_angle ? 92.0f : 114.0f;
    } else { // AFTER_TRACKER (region == 2)
      min_cut = neg_angle ? 34.0f : 96.0f;
      max_cut = neg_angle ? 124.0f : 124.0f;
    }
  } else if (sectorType == 4 || sectorType == 5) { // EU sectors
    if (region == 0) { // BEFORE_ST
        min_cut = neg_angle ? -2.0f : -4.0f;
        max_cut = neg_angle ? 106.0f : 116.0f;
      }
    // region 1: no cuts (min_cut and max_cut remain -9999)
    } else if (sectorType == 6 || sectorType == 9) { // DC sectors
    // Only relevant in region 2 (AFTER_TRACKER)
    if (region == 2) {
    min_cut = neg_angle ? 56.0f : 72.0f;
    max_cut = neg_angle ? 126.0f : 162.0f;
    }
  }
  
  // Apply cuts with buffer
  if (min_cut > -9000.0f && min_dT > min_cut - buffer && min_dT < max_cut + buffer) {
    passCRV = false;
  }
    

  return passCRV;
}
    
    
    
// OPTIMIZED: Lookup table approach for sector cuts
inline bool pass_sector_crv_time_cut(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)
{
    constexpr float buffer = 5.0f;
  bool passCRV = true;

  for (int coinc_index = 0; coinc_index < crvcoincs.size(); coinc_index++)
  {
    mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(coinc_index);
    float min_dT = trkfit_time - crvcoinc.time;
    float z = crvcoinc.pos.Z();
    int sectorType = crvcoinc.sectorType;
    bool neg_angle = crvcoinc.angle < 0;

    // Determine z-region
    int region;
    if (sectorType == 3) {
      region = (z < -5727.1f) ? 0 : (z < 1500.0f) ? 1 : 2;
    } else if (sectorType == 1 || sectorType == 2) {
      region = (z < -6300.0f) ? 0 : (z < 1500.0f) ? 1 : 2;
    } else if (sectorType == 4 || sectorType == 5) {
      region = (z < -5727.1f) ? 0 : 1;
    } else {
      region = 2;
    }

    // Define cuts based on sector type, region, and angle
    float min_cut = -9999.0f, max_cut = -9999.0f;

    if (sectorType == 3) { // T sectors
      if (region == 0) { // BEFORE_ST
        if (neg_angle) {
          min_cut = (z > -8211.1f) ? -2.0f : 12.0f;
          max_cut = (z > -8211.1f) ? 100.0f : 102.0f;
        } else {
          min_cut = 0.0f;
          max_cut = 94.0f;
        }
      } else if (region == 1) { // IN_BETWEEN
        min_cut = neg_angle ? -10.0f : 8.0f;
        max_cut = neg_angle ? 134.0f : 118.0f;
      } else { // AFTER_TRACKER (region == 2)
        min_cut = 16.0f;
        max_cut = neg_angle ? 162.0f : 148.0f;
      }
    } else if (sectorType == 1) { // R sector
      if (region == 0) { // BEFORE_ST
        min_cut = neg_angle ? 8.0f : 24.0f;
        max_cut = neg_angle ? 92.0f : 74.0f;
      } else if (region == 1) { // IN_BETWEEN
        min_cut = neg_angle ? 14.0f : 6.0f;
        max_cut = neg_angle ? 124.0f : 146.0f;
      } else { // AFTER_TRACKER (region == 2)
        min_cut = neg_angle ? 44.0f : 80.0f;
        max_cut = 146.0f;
      }
    } else if (sectorType == 2) { // L sector
      if (region == 0) { // BEFORE_ST
        min_cut = neg_angle ? 28.0f : 8.0f;
        max_cut = neg_angle ? 70.0f : 58.0f;
      } else if (region == 1) { // IN_BETWEEN
        min_cut = neg_angle ? 8.0f : 10.0f;
        max_cut = neg_angle ? 92.0f : 114.0f;
      } else { // AFTER_TRACKER (region == 2)
        min_cut = neg_angle ? 34.0f : 96.0f;
        max_cut = neg_angle ? 124.0f : 124.0f;
      }
    } else if (sectorType == 4 || sectorType == 5) { // EU sectors
      if (region == 0) { // BEFORE_ST
        min_cut = neg_angle ? -2.0f : -4.0f;
        max_cut = neg_angle ? 106.0f : 116.0f;
      }
      // region 1: no cuts (min_cut and max_cut remain -9999)
    } else if (sectorType == 6 || sectorType == 9) { // DC sectors
      // Only relevant in region 2 (AFTER_TRACKER)
      if (region == 2) {
      min_cut = neg_angle ? 56.0f : 72.0f;
      max_cut = neg_angle ? 126.0f : 162.0f;
      }
    }

    // Apply cuts with buffer
    if (min_cut > -9000.0f && min_dT > min_cut - buffer && min_dT < max_cut + buffer) {
      passCRV = false;
    }
  }

  return passCRV;
}

// OPTIMIZED: Check if ANY coincidence is in veto window
inline bool pass_sector_crv_time_cut_standard(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)
{
    constexpr float min_dT_cut = 0.0f;
    constexpr float max_dT_cut = 150.0f;

    for (const auto& crvcoinc : crvcoincs) {
        const float dT = trkfit_time - crvcoinc.time;
        if (dT > min_dT_cut && dT < max_dT_cut) {
            return false; // Veto event
        }
    }

    return true;
}


inline bool coinc_pass_sector_crv_time_cut_standard(mu2e::CrvHitInfoReco& crvcoinc, float trkfit_time)
{

  constexpr float min_dT_cut = 0.0f;
  constexpr float max_dT_cut = 150.0f;
  
  const float dT = trkfit_time - crvcoinc.time;
  if (dT > min_dT_cut && dT < max_dT_cut) {
    return false;
  }

  return true;
    
    
}
void printPEsPerLayer(const mu2e::CrvHitInfoReco& crvcoinc);


inline std::vector<mu2e::CrvHitInfoReco> vetoed_coincidences_standard(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)
{

  std::vector<mu2e::CrvHitInfoReco> vetoed;

  for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++)
    {
      mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(crvcoinc_index); 
      
      if (coinc_pass_sector_crv_time_cut_standard(crvcoinc,trkfit_time) == false)
	{
	  vetoed.push_back(crvcoinc);
	}
    }

  return vetoed;
}

inline std::vector<mu2e::CrvHitInfoReco> vetoed_coincidences_sector(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)
{       					

  std::vector<mu2e::CrvHitInfoReco> vetoed;

  for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++)
    {
      mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(crvcoinc_index);

      if (coinc_pass_sector_crv_time_cut(crvcoinc,trkfit_time) == false)
        {
          vetoed.push_back(crvcoinc);
        }
    }

  return vetoed;
}

  
								 


#endif // DEFINES_HH
