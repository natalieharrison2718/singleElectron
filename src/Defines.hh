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
    const ROOT::VecOps::RVec<Float_t>& calo_dt
);

// Debug helper to print MC genealogy for selected events (keeps signature from original code).
std::vector<mu2e::TrackEvent> printSimInfo(
    const std::vector<std::vector<mu2e::SimInfo>>& simInfo,
    int eventnum,
    int event_subrun
);

// Find the SimInfo entry considered the "primary" parent (largest momentum)
// Accepts genealogy by value in original code; returning SimInfo by value.
mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy);

// Find the SimInfo that best corresponds to the reconstructed track (e.g. max nhits).
// Accepts genealogy by const reference and optional debug flag (default false).
mu2e::SimInfo findTrackParent(const std::vector<mu2e::SimInfo>& genealogy, bool debug = false);

// Find index of track parent in genealogy (kept for compatibility)
int findTrackParentIndex(const std::vector<mu2e::SimInfo>& genealogy);

// Simple filter helpers that operate on vectors of TrackEvent.
// Accept inputs by const reference and return a new vector of TrackEvent.
std::vector<mu2e::TrackEvent> tracks_pass_upstream(const std::vector<mu2e::TrackEvent>& trackEvents);
std::vector<mu2e::TrackEvent> tracks_pass_trkpid(const std::vector<mu2e::TrackEvent>& trackEvents,
                                                 int requested_trkpid,
                                                 float trkpid_cut);
std::vector<mu2e::TrackEvent> tracks_status_trkpid(const std::vector<mu2e::TrackEvent>& trackEvents,
                                                   int requested_trkpid);

#endif // DEFINES_HH
