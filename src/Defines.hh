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

// Return the earliest sid==0 segment index, or -1 if none exists.
inline int findEarliestFrontSegmentIndex(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    int earliest_index = -1;
    float earliest_time = std::numeric_limits<float>::infinity();

    for (std::size_t i = 0; i < segments.size(); ++i) {
        const auto& segment = segments[i];

        if (segment.sid != 0) {
            continue;
        }

        if (earliest_index < 0 || segment.time < earliest_time) {
            earliest_index = static_cast<int>(i);
            earliest_time = segment.time;
        }
    }

    return earliest_index;
}

// True if the track has any sid==0 / PFront segment.
inline bool hasFrontSegment(
    const std::vector<mu2e::TrkSegInfo>& segments)
{
    return findEarliestFrontSegmentIndex(segments) >= 0;
}

// Build a compact cache for a single outer track.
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
    cache.pz = front.mom.Z();
    cache.x = front.pos.X();
    cache.y = front.pos.Y();
    cache.z = front.pos.Z();
    cache.momentum_magnitude = front.mom.R();

    return cache;
}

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
// Use the earliest sid==0 segment and its pz.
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

// -----------------------------------------------------------------------------
// CRV standard logic
// -----------------------------------------------------------------------------
inline bool pass_sector_crv_time_cut_standard(
    const std::vector<mu2e::CrvHitInfoReco>& coincidences,
    float track_time)
{
    constexpr float min_dt = 0.0f;
    constexpr float max_dt = 150.0f;

    for (const auto& c : coincidences) {
        const float dt = track_time - c.time;

        if (dt > min_dt && dt < max_dt) {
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
    std::vector<mu2e::CrvHitInfoReco> vetoed;
    vetoed.reserve(coincidences.size());

    for (const auto& c : coincidences) {
        const float dt = track_time - c.time;

        if (dt > 0.0f && dt < 150.0f) {
            vetoed.push_back(c);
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