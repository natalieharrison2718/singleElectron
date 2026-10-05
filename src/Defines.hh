#ifndef DEFINES_HH
#define DEFINES_HH

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <ROOT/RVec.hxx>
#include <TBranch.h>
#include <TEfficiency.h>
#include <TH1F.h>
#include <TLorentzVector.h>

#include "MCRelationship.hh"
#include "RootVectors.hh"
#include "SectorModuleBoundaries_2.hh"
#include "TrackEvent.hh"

namespace mu2e {

// -----------------------------------------------------------------------------
// Direction enum
// -----------------------------------------------------------------------------
enum class TrackDirection {
    Downstream,
    Upstream,
    Unknown
};

// -----------------------------------------------------------------------------
// Surface constants for ConvAna/TT_Front semantics
// -----------------------------------------------------------------------------
inline constexpr int kSurfaceTTFront = 0;
inline constexpr int kSurfaceTTMid   = 1;
inline constexpr int kSurfaceTTBack  = 2;

// ST (stopping target) surface IDs.
// NOTE: verify these match the actual sid values in your local ntuple's
// SurfaceId enum (from Offline). Adjust if your TrkSegInfo::sid uses
// different numeric codes for the stopping-target surfaces.
inline constexpr int kSurfaceSTFront = 3;
inline constexpr int kSurfaceSTBack  = 4;
inline constexpr int kSurfaceSTOuter = 5;
inline constexpr int kSurfaceSTInner = 6;


// -----------------------------------------------------------------------------
// Track segment compatibility helpers
// -----------------------------------------------------------------------------

// Equivalent to Track_t::SegmentIndex(surface).
// Selects the earliest-in-time segment with the requested surface ID.
inline int trackSegmentIndex(
    const std::vector<mu2e::TrkSegInfo>& segments,
    int surface)
{
    int found = -1;

    for (std::size_t index = 0; index < segments.size(); ++index) {
        const auto& current = segments[index];

        if (static_cast<int>(current.sid) != surface) {
            continue;
        }

        if (found < 0 ||
            segments[static_cast<std::size_t>(found)].time > current.time) {
            found = static_cast<int>(index);
        }
    }

    return found;
}

// Equivalent to Track_t::Segment(surface).
inline const mu2e::TrkSegInfo* trackSegment(
    const std::vector<mu2e::TrkSegInfo>& segments,
    int surface)
{
    const int index = trackSegmentIndex(segments, surface);

    if (index < 0) {
        return nullptr;
    }

    return &segments[static_cast<std::size_t>(index)];
}

// Equivalent to Track_t::LHSegment(surface).
inline const mu2e::LoopHelixInfo* trackLHSegment(
    const std::vector<mu2e::TrkSegInfo>& segments,
    const std::vector<mu2e::LoopHelixInfo>& loopHelices,
    int surface)
{
    const int index = trackSegmentIndex(segments, surface);

    if (index < 0 ||
        index >= static_cast<int>(loopHelices.size())) {
        return nullptr;
    }

    return &loopHelices[static_cast<std::size_t>(index)];
}

// Equivalent to Track_t::PSegment(surface).
inline float trackPSegment(
    const std::vector<mu2e::TrkSegInfo>& segments,
    int surface)
{
    const auto* seg = trackSegment(segments, surface);

    return seg ? static_cast<float>(seg->mom.R()) : 0.0f;
}

// Equivalent to Track_t::PTSegment(surface).
inline float trackPTSegment(
    const std::vector<mu2e::TrkSegInfo>& segments,
    int surface)
{
    const auto* seg = trackSegment(segments, surface);

    if (!seg) {
        return -1.0f;
    }

    return std::hypot(
        static_cast<float>(seg->mom.X()),
        static_cast<float>(seg->mom.Y()));
}

// Equivalent to Track_t::PZSegment(surface).
inline float trackPZSegment(
    const std::vector<mu2e::TrkSegInfo>& segments,
    int surface)
{
    const auto* seg = trackSegment(segments, surface);

    return seg ? static_cast<float>(seg->mom.Z()) : 0.0f;
}

// Equivalent to Track_t::TanDipSegment(surface).
inline float trackTanDipSegment(
    const std::vector<mu2e::TrkSegInfo>& segments,
    const std::vector<mu2e::LoopHelixInfo>& loopHelices,
    int surface)
{
    const auto* loopHelix =
        trackLHSegment(segments, loopHelices, surface);

    if (loopHelix) {
        return loopHelix->tanDip;
    }

    const float pt = trackPTSegment(segments, surface);
    const float pz = trackPZSegment(segments, surface);

    if (pt <= 0.0f || pz == 0.0f) {
        return -100.0f;
    }

    return pz / pt;
}

// Equivalent to Track_t::TanDipFront().
inline float trackTanDipFront(
    const std::vector<mu2e::TrkSegInfo>& segments,
    const std::vector<mu2e::LoopHelixInfo>& loopHelices)
{
    return trackTanDipSegment(
        segments,
        loopHelices,
        kSurfaceTTFront);
}

inline int frontSegmentIndex(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return trackSegmentIndex(segments, kSurfaceTTFront);
}

inline float trackPFront(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return trackPSegment(segments, kSurfaceTTFront);
}

inline float trackPTFront(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return trackPTSegment(segments, kSurfaceTTFront);
}

inline float trackPZFront(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return trackPZSegment(segments, kSurfaceTTFront);
}


// -----------------------------------------------------------------------------                  
// ST-boundary helper                                                                             
// -----------------------------------------------------------------------------                  
// Same idea as Track_t::STBoundary(): true if any ST segment exists.                             
// This is a track-level boolean used by the cut machinery.                                       
inline bool track_has_st_boundary(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    const std::vector<int> st_surfaces = {
        static_cast<int>(mu2e::SurfaceIdDetail::ST_Front),
        static_cast<int>(mu2e::SurfaceIdDetail::ST_Back),
        static_cast<int>(mu2e::SurfaceIdDetail::ST_Outer),
        static_cast<int>(mu2e::SurfaceIdDetail::ST_Inner)
    };

    for (const int surface : st_surfaces) {
        if (trackSegmentIndex(segments, surface) >= 0) {
            return true;
        }
    }

    return false;
}
  
// -----------------------------------------------------------------------------
// PFront/front-segment cache
// -----------------------------------------------------------------------------
struct FrontSegmentCache {
    bool has_front = false;
    int index = -1;
    float time = std::numeric_limits<float>::quiet_NaN();
    float pz = 0.0f;
    float x = 0.0f;
    float y = 0.0f;
    float z = 0.0f;
    float momentum_magnitude = 0.0f;

    // ConvAna-compatible TanDipFront value.
    // When loop-helix info is available, this is LoopHelixInfo::tanDip.
    // Otherwise it is the pz / pt fallback value.
    float tan_dip = -100.0f;
};

// Metadata shared by candidate construction and the per-track veto
// calculations. Each track's segment vector is scanned only once while
// building this table.
struct TrackVetoMetadata {
    FrontSegmentCache front;
    TrackDirection direction = TrackDirection::Unknown;
    bool good = false;
};

struct TrackVetoMetadataTable {
    std::vector<TrackVetoMetadata> tracks;

    // Preserves the previous behavior of returning an all-pass mask if either
    // quality input vector is shorter than the outer track vector.
    bool has_complete_quality_inputs = false;
};

// Return the earliest TT_Front segment index, or -1 if none exists.
inline int findEarliestFrontSegmentIndex(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return frontSegmentIndex(segments);
}

// True if the track has any TT_Front / PFront segment.
inline bool hasFrontSegment(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return findEarliestFrontSegmentIndex(segments) >= 0;
}

// Build a compact cache for a single outer track.
//
// This overload preserves the existing API and uses the momentum-based
// fallback because no loop-helix vector was supplied.
inline FrontSegmentCache makeFrontSegmentCache(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    FrontSegmentCache cache;

    const int front_index =
        findEarliestFrontSegmentIndex(segments);

    if (front_index < 0) {
        return cache;
    }

    const auto& front =
        segments[static_cast<std::size_t>(front_index)];

    cache.has_front = true;
    cache.index = front_index;
    cache.time = front.time;
    cache.pz = front.mom.z();
    cache.x = front.pos.X();
    cache.y = front.pos.Y();
    cache.z = front.pos.Z();
    cache.momentum_magnitude = front.mom.r();

    const float pt = front.mom.rho();
    const float pz = front.mom.z();

    if (pt > 0.0f && pz != 0.0f) {
        cache.tan_dip = pz / pt;
    }

    return cache;
}

// Build a front-segment cache using the stored LoopHelixInfo::tanDip value
// whenever it is available.
inline FrontSegmentCache makeFrontSegmentCache(
    const std::vector<mu2e::TrkSegInfo>& segments,
    const std::vector<mu2e::LoopHelixInfo>& loopHelices)
{
    FrontSegmentCache cache;

    const int front_index =
        findEarliestFrontSegmentIndex(segments);

    if (front_index < 0) {
        return cache;
    }

    const auto& front =
        segments[static_cast<std::size_t>(front_index)];

    cache.has_front = true;
    cache.index = front_index;
    cache.time = front.time;
    cache.pz = front.mom.z();
    cache.x = front.pos.X();
    cache.y = front.pos.Y();
    cache.z = front.pos.Z();
    cache.momentum_magnitude = front.mom.r();
    cache.tan_dip = trackTanDipFront(segments, loopHelices);

    return cache;
}

// Match ConvAna/Track_t's earliest TT_Front direction logic.
inline TrackDirection classify_track_direction_from_pz(
    float pz)
{
    if (pz > 0.0f) {
        return TrackDirection::Downstream;
    }

    if (pz < 0.0f) {
        return TrackDirection::Upstream;
    }

    return TrackDirection::Unknown;
}

// Match the Python-style “earliest TT_Front/PFront” direction logic.
inline TrackDirection classify_track_direction_tt_front_earliest(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    const FrontSegmentCache front =
        makeFrontSegmentCache(segments);

    if (!front.has_front) {
        return TrackDirection::Unknown;
    }

    return classify_track_direction_from_pz(front.pz);
}

inline bool is_downstream_tt_front_earliest(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return classify_track_direction_tt_front_earliest(segments) ==
           TrackDirection::Downstream;
}

inline bool is_upstream_tt_front_earliest(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return classify_track_direction_tt_front_earliest(segments) ==
           TrackDirection::Upstream;
}

// Earliest TT_Front/PFront time or NaN if absent.
inline float earliest_tt_front_time(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return makeFrontSegmentCache(segments).time;
}

// Build all per-track direction/front-time metadata in one pass over each
// track's segment vector.
TrackVetoMetadataTable build_track_veto_metadata(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit);

// -----------------------------------------------------------------------------
// Basic helpers
// -----------------------------------------------------------------------------
inline bool is_good_track(
    int trk_status,
    int track_goodfit)
{
    return trk_status >= 0 &&
           track_goodfit != 0;
}

// -----------------------------------------------------------------------------
// Candidate vector helpers
// -----------------------------------------------------------------------------
using TrackEventPredicate =
    std::function<bool(const mu2e::TrackEvent&)>;

// This helper is retained for callers that explicitly need a copied vector.
inline std::vector<mu2e::TrackEvent> filter_track_events(
    const std::vector<mu2e::TrackEvent>& tracks,
    const TrackEventPredicate& predicate)
{
    std::vector<mu2e::TrackEvent> filtered;
    filtered.reserve(tracks.size());

    for (const auto& track : tracks) {
        if (predicate(track)) {
            filtered.push_back(track);
        }
    }

    return filtered;
}

// Indices into the single canonical TrackEvent vector. Cut stages should
// carry these indices rather than copying TrackEvent objects.
using TrackEventIndices =
    std::vector<std::size_t>;

inline TrackEventIndices make_track_event_indices(
    const std::vector<mu2e::TrackEvent>& tracks)
{
    TrackEventIndices indices;
    indices.reserve(tracks.size());

    for (std::size_t i = 0; i < tracks.size(); ++i) {
        indices.push_back(i);
    }

    return indices;
}

inline TrackEventIndices filter_track_event_indices(
    const std::vector<mu2e::TrackEvent>& tracks,
    const TrackEventIndices& input_indices,
    const TrackEventPredicate& predicate)
{
    TrackEventIndices output;
    output.reserve(input_indices.size());

    for (const std::size_t index : input_indices) {
        if (index >= tracks.size()) {
            continue;
        }

        if (predicate(tracks[index])) {
            output.push_back(index);
        }
    }

    return output;
}

// -----------------------------------------------------------------------------
// Per-track veto masks
// -----------------------------------------------------------------------------

// Fast overload: consumes metadata that has already been computed.
std::vector<bool> compute_upstream_veto_per_track(
    const TrackVetoMetadataTable& metadata,
    float dt_min_ns,
    float dt_max_ns);

// Compatibility overload for existing callers. This builds the metadata table
// internally and delegates to the fast overload.
std::vector<bool> compute_upstream_veto_per_track(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit,
    float dt_min_ns,
    float dt_max_ns);

// Fast overload: consumes metadata that has already been computed.
std::vector<bool> compute_no_multi_trk_veto_per_track(
    const TrackVetoMetadataTable& metadata,
    const ROOT::VecOps::RVec<Int_t>& track_pdg,
    bool is_minus_sign_analysis = true,
    float dt_threshold_ns = 150.0f);

// Compatibility overload for existing callers.
std::vector<bool> compute_no_multi_trk_veto_per_track(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& track_pdg,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit,
    bool is_minus_sign_analysis = true,
    float dt_threshold_ns = 150.0f);

// -----------------------------------------------------------------------------
// Candidate construction
// -----------------------------------------------------------------------------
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
    const ROOT::VecOps::RVec<Bool_t>& trk_tsdainter,
    const ROOT::VecOps::RVec<Float_t>& trkpid);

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
    const ROOT::VecOps::RVec<Bool_t>& trk_tsdainter,
    const ROOT::VecOps::RVec<Bool_t>& trk_opainter);

// -----------------------------------------------------------------------------
// CRV ordering helpers
// -----------------------------------------------------------------------------
mu2e::CrvHitInfoReco find_trigger_crvcoinc(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time);

mu2e::CrvHitInfoReco min_dT_coincidence_sort(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time);

mu2e::CrvHitInfoReco trigger_coincidence_sort(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time);

mu2e::CrvHitInfoReco ymax_coincidence_sort(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs);

float findCRVPEThresholdCompare(
    const mu2e::CrvHitInfoReco& crvcoinc);

void printPEsPerLayer(
    const mu2e::CrvHitInfoReco& crvcoinc);

float set_crv_min_dT(
    mu2e::TrackEvent& trackEvent,
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time);

float set_crv_min_dT_to_mid_dT_dist(
    mu2e::TrackEvent& trackEvent,
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time);

float set_crv_absolute_min_dT(
    mu2e::TrackEvent& trackEvent,
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time);

std::map<std::array<float, 4>, std::array<float, 4>> find_PEsPerLayer(
    mu2e::CrvHitInfoReco crvcoinc);

// -----------------------------------------------------------------------------
// Segment-cache convenience helpers
// -----------------------------------------------------------------------------
inline bool track_has_front_segment(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return hasFrontSegment(segments);
}

inline int track_front_segment_index(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return findEarliestFrontSegmentIndex(segments);
}

inline FrontSegmentCache track_front_segment_cache(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return makeFrontSegmentCache(segments);
}

inline FrontSegmentCache track_front_segment_cache(
    const std::vector<mu2e::TrkSegInfo>& segments,
    const std::vector<mu2e::LoopHelixInfo>& loopHelices)
{
    return makeFrontSegmentCache(segments, loopHelices);
}

// -----------------------------------------------------------------------------
// CRV standard logic
// -----------------------------------------------------------------------------
inline bool pass_sector_crv_time_cut_standard(
    const std::vector<mu2e::CrvHitInfoReco>& coincidences,
    float track_time)
{
    

  for (const auto& crvcoinc : coincidences) {
        const float min_dT = track_time - crvcoinc.time;

        if (min_dT > 0.0f &&
            min_dT < 150.0f) {
            return false;
        }
    }

    return true;
}

inline bool all_coinc_pass_crv_start_end_time_cut(
    const std::vector<mu2e::CrvHitInfoReco>& coincidences,
    float cutoff)
{
    for (const auto& c : coincidences) {
        if (c.timeStart >= cutoff) {
            return false;
        }
    }

    return true;
}

inline std::vector<mu2e::CrvHitInfoReco> vetoed_coincidences_standard(
    const std::vector<mu2e::CrvHitInfoReco>& coincidences,
    float track_time)
{
  /*
    std::vector<mu2e::CrvHitInfoReco> vetoed;
    vetoed.reserve(coincidences.size());

    for (const auto& c : coincidences) {
        const float min_dT = track_time - c.time;

        if (min_dT > 0.0f && min_dT < 150.0f) {
            vetoed.push_back(c);
        }
    }

    return vetoed;
  */

  std::vector<mu2e::CrvHitInfoReco> vetoed;
    vetoed.reserve(coincidences.size());

    for (const auto& crvcoinc : coincidences) {
        const float min_dT = track_time - crvcoinc.time;

        if (min_dT > 0.0f &&
            min_dT < 150.0f) {
            vetoed.push_back(crvcoinc);
        }
    }

    return vetoed;
}

inline bool pass_sector_crv_time_cut(
    const std::vector<mu2e::CrvHitInfoReco>& coincidences,
    const std::vector<mu2e::CrvHitInfoMC>&,
    float track_time)
{
    return pass_sector_crv_time_cut_standard(
        coincidences,
        track_time);
}

inline std::vector<mu2e::CrvHitInfoReco> vetoed_coincidences_sector(
    const std::vector<mu2e::CrvHitInfoReco>& coincidences,
    float track_time)
{
    return vetoed_coincidences_standard(
        coincidences,
        track_time);
}

// -----------------------------------------------------------------------------
// Simulation genealogy helpers
// -----------------------------------------------------------------------------
inline mu2e::SimInfo findPrimaryParent(
    const std::vector<mu2e::SimInfo>& genealogy)
{
    if (genealogy.empty()) {
        return mu2e::SimInfo();
    }

    auto it =
        std::max_element(
            genealogy.begin(),
            genealogy.end(),
            [](const mu2e::SimInfo& a,
               const mu2e::SimInfo& b) {
                return a.mom.R() < b.mom.R();
            });

    return *it;
}

inline mu2e::SimInfo findTrackParent(
    const std::vector<mu2e::SimInfo>& genealogy,
    bool debug = false)
{
    if (genealogy.empty()) {
        return mu2e::SimInfo();
    }

    auto it =
        std::max_element(
            genealogy.begin(),
            genealogy.end(),
            [debug](const mu2e::SimInfo& a,
                    const mu2e::SimInfo& b) {
                if (debug) {
                    std::cout
                        << "comparing nhits: "
                        << a.nhits
                        << " vs "
                        << b.nhits
                        << std::endl;
                }

                return a.nhits < b.nhits;
            });

    if (debug && it != genealogy.end()) {
        std::cout
            << "max nhits = "
            << it->nhits
            << ", pdg = "
            << it->pdg
            << std::endl;
    }

    return *it;
}

} // namespace mu2e

#endif // DEFINES_HH
