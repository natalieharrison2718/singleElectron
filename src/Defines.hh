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

// CRV functions

// Around line 295-301, replace the function declarations with:
mu2e::CrvHitInfoReco find_trigger_crvcoinc(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
float set_crv_min_dT(mu2e::TrackEvent& trackEvent0, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
float set_crv_absolute_min_dT(mu2e::TrackEvent& trackEvent0, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco min_dT_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco trigger_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco ymax_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs);

float findCRVPEThresholdCompare(const mu2e::CrvHitInfoReco& crvcoinc);


// OPTIMIZED: Find primary parent using max_element instead of full sort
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

// OPTIMIZED: Find track parent using max_element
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

// OPTIMIZED: Filter with reserve and range-based for
inline std::vector<mu2e::TrackEvent> tracks_pass_upstream(const std::vector<mu2e::TrackEvent>& trackEvents)
{
    std::vector<mu2e::TrackEvent> filtered;
    filtered.reserve(trackEvents.size()); // Avoid reallocations

    for (const auto& trackEvent : trackEvents) {
        if (trackEvent.get_upstream() > -1) {
            filtered.push_back(trackEvent);
        }
    }

    return filtered;
}

// OPTIMIZED: Simplified logic and reserve
inline std::vector<mu2e::TrackEvent> tracks_pass_trkpid(
    const std::vector<mu2e::TrackEvent>& trackEvents,
    int requested_trkpid,
    float trkpid_cut)
{
    std::vector<mu2e::TrackEvent> filtered;

    // If trkpid_cut is non-zero, return all events
    if (trkpid_cut != 0) {
        return trackEvents; // Return copy efficiently
    }

    filtered.reserve(trackEvents.size());
    
    for (const auto& trackEvent : trackEvents) {
        if (trackEvent.get_trkpid() == requested_trkpid) {
            filtered.push_back(trackEvent);
        }
    }

    return filtered;
}

// CRV quality cuts
inline bool coinc_pass_crv_quality_cut(const mu2e::CrvHitInfoReco& crvcoinc)
{
    return (crvcoinc.PEs > 336 && 
            crvcoinc.PEs / crvcoinc.nHits > 21 && 
            crvcoinc.timeEnd - crvcoinc.timeStart < 66 && 
            crvcoinc.timeEnd > crvcoinc.timeStart && 
            crvcoinc.nHits >= 6);
}

inline bool coinc_pass_crv_quality_cut_aw(const mu2e::CrvHitInfoReco& crvcoinc)
{
    return (crvcoinc.PEs / crvcoinc.nHits > 25 && 
            crvcoinc.timeEnd - crvcoinc.timeStart < 175 && 
            crvcoinc.timeEnd > crvcoinc.timeStart && 
            crvcoinc.nHits >= 15);
}

inline bool coinc_pass_crv_start_end_time_cut(const mu2e::CrvHitInfoReco& crvcoinc)
{
    return (crvcoinc.timeStart > 420 && crvcoinc.timeEnd < 1700);
}

// OPTIMIZED: Single loop instead of two separate loops
inline bool track_pass_all_crv_cut(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs)
{
    if (crvcoincs.empty()) return true;

    for (const auto& crvcoinc : crvcoincs) {
        if (!coinc_pass_crv_quality_cut(crvcoinc) || 
            !coinc_pass_crv_start_end_time_cut(crvcoinc)) {
            return false;
        }
    }

    return true;
}

// OPTIMIZED: Reduced code duplication with helper struct
inline bool pass_sector_crv_time_cut(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)
{
    constexpr float buffer = 5.0f;

    // Helper lambda to check if dT is in range
    auto in_range = [](float dT, float min_val, float max_val, float buf) {
        return (min_val > -9000) && (dT > min_val - buf) && (dT < max_val + buf);
    };

    for (const auto& crvcoinc : crvcoincs) {
        const float min_dT = trkfit_time - crvcoinc.time;
        const float z = crvcoinc.pos.Z();
        const int sectorType = crvcoinc.sectorType;
        const bool neg_angle = crvcoinc.angle < 0;

        // Determine z-region
        enum ZRegion { BEFORE_ST, IN_BETWEEN, AFTER_TRACKER };
        ZRegion region;
        
        if (sectorType == 3) {
            if (z < -5727.1) region = BEFORE_ST;
            else if (z < 1500) region = IN_BETWEEN;
            else region = AFTER_TRACKER;
        } else if (sectorType == 1 || sectorType == 2) {
            if (z < -6300) region = BEFORE_ST;
            else if (z < 1500) region = IN_BETWEEN;
            else region = AFTER_TRACKER;
        } else if (sectorType == 4 || sectorType == 5) {
            region = (z < -5727.1) ? BEFORE_ST : IN_BETWEEN;
        } else { // 6, 9, others
            region = AFTER_TRACKER;
        }

        // Define cuts based on sector type, region, and angle
        float min_cut = -9999, max_cut = -9999;

        if (sectorType == 3) { // T sectors
            if (region == BEFORE_ST) {
                if (neg_angle) {
                    // T3 vs other T modules
                    if (z > -8211.1) { min_cut = 24; max_cut = 82; }
                    else { min_cut = 24; max_cut = 92; }
                } else {
                    min_cut = 36; max_cut = 74;
                }
            } else if (region == IN_BETWEEN) {
                min_cut = neg_angle ? 6 : 8;
                max_cut = neg_angle ? 134 : 118;
            } else { // AFTER_TRACKER
                min_cut = neg_angle ? 20 : 16;
                max_cut = neg_angle ? 162 : 148;
            }
        } else if (sectorType == 1) { // R sector
            if (region == BEFORE_ST) {
                min_cut = neg_angle ? 34 : 26;
                max_cut = neg_angle ? 60 : 74;
            } else if (region == IN_BETWEEN) {
                min_cut = neg_angle ? 14 : 8;
                max_cut = neg_angle ? 124 : 146;
            } else { // AFTER_TRACKER
                min_cut = 80; max_cut = 146;
            }
        } else if (sectorType == 2) { // L sector
            if (region == BEFORE_ST) {
                min_cut = neg_angle ? 34 : 38;
                max_cut = neg_angle ? 62 : 56;
            } else if (region == IN_BETWEEN) {
                min_cut = neg_angle ? 8 : 18;
                max_cut = neg_angle ? 92 : 114;
            } else { // AFTER_TRACKER
                min_cut = neg_angle ? 34 : 96;
                max_cut = neg_angle ? 62 : 114;
            }
        } else if (sectorType == 4 || sectorType == 5) { // E, U
            if (region == BEFORE_ST) {
                min_cut = neg_angle ? 34 : 50;
                max_cut = neg_angle ? 54 : 66;
            }
        } else if (sectorType == 6 || sectorType == 9) { // D, C
            min_cut = 76;
            max_cut = neg_angle ? 126 : 162;
        }

        if (in_range(min_dT, min_cut, max_cut, buffer)) {
            return false; // Failed CRV cut
        }
    }

    return true; // Passed all CRV cuts
}

// OPTIMIZED: Fixed logic bug - should check if ANY coincidence is in range
inline bool pass_sector_crv_time_cut_standard(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)
{
    constexpr float min_dT_cut = 0.0f;
    constexpr float max_dT_cut = 150.0f;

    for (const auto& crvcoinc : crvcoincs) {
        const float dT = trkfit_time - crvcoinc.time;
        if (dT > min_dT_cut && dT < max_dT_cut) {
            return false; // Veto event - found coincidence in veto window
        }
    }

    return true; // No coincidences in veto window
}

#endif // DEFINES_HH
