/*                                                                                                                  
// ============================================================================                                      
// Defines.cc                                                                                                 
//                                                                                                                  
// Author: Natalie Harrison                                                                                         
// Reorganization and documentation updates: GitHub Copilot                                                         
// Last edited: 2026-11-02                                                                                          
// ============================================================================
*/

#include "Defines.hh"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

//TBB is used to parallelize per-track TrackEvent construction when ROOT implicit multithreading is disabled, while thread-local vectors avoid concurrent writes during candidate collection. Always prefer multithreading
#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>

#include "TBranch.h"
#include "TF1.h"
#include "TH1F.h"

#include <ROOT/RDataFrame.hxx>
#include "EventNtuple/rooutil/inc/Track.hh"
#include "Mu2eEvtAna/inc/Track_t.hh"

// Event-level helpers used by EventWide2025.cc to construct TrackEvent
// candidates, compute per-track veto flags, and derive CRV coincidence
// quantities. EventNtuple provides the ntuple data types; TrackEvent's
// stored analysis fields are in TrackEvent.hh.
namespace mu2e {

namespace {

struct FrontTrackValues {
    float momentum;
    float time;
    float d0;
    float tanDip;
};

FrontTrackValues calculateFrontTrackValues(
    const mu2e::TrkSegInfo& frontSegment,
    const mu2e::LoopHelixInfo& frontLoopHelix)
{
    std::vector<mu2e::TrkSegInfo> segments{frontSegment};
    std::vector<mu2e::LoopHelixInfo> loopHelices{frontLoopHelix};
    mu2e::TrkInfo trkInfo;
    mu2e::TrkCaloHitInfo caloHit;
    rooutil::Track ntupleTrack(&trkInfo, &segments, &caloHit);
    ntupleTrack.trksegpars_lh = &loopHelices;

    Mu2eEvtAna::Track_t track;
    track.track_ = &ntupleTrack;
    return {
        track.PFront(),
        track.TFront(),
        track.D0Front(),
        track.TanDipFront()
    };
}

// The nested inputs below are indexed by reconstructed track. Reject an event
// if the corresponding outer collections disagree, before using shared indices.
bool compatibleOuterTrackSizes(
    const std::vector<std::vector<mu2e::SimInfo>>& trkmcsim,
    const std::vector<std::vector<mu2e::SurfaceStepInfo>>& trksegsmc,
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const std::vector<std::vector<mu2e::LoopHelixInfo>>& loopHelixInfo)
{
    return trkmcsim.size() == trksegsmc.size() &&
           trkmcsim.size() == trkSegsInfo.size() &&
           trkmcsim.size() == loopHelixInfo.size();
}

// Copy optional per-track tracker/MC counts when those branches contain this
// track. The boolean branch values are encoded into TrackEvent's integer flags.
void assignOptionalTrackFields(
    mu2e::TrackEvent& output,
    std::size_t track,
    const ROOT::VecOps::RVec<Int_t>& trkmc_nstup,
    const ROOT::VecOps::RVec<Int_t>& trkmc_nstdown,
    const ROOT::VecOps::RVec<Int_t>& trkmc_nipaup,
    const ROOT::VecOps::RVec<Int_t>& trkmc_nipadown,
    const ROOT::VecOps::RVec<Int_t>& trk_nstup,
    const ROOT::VecOps::RVec<Int_t>& trk_nstdown,
    const ROOT::VecOps::RVec<Int_t>& trk_nipaup,
    const ROOT::VecOps::RVec<Int_t>& trk_nipadown,
    const ROOT::VecOps::RVec<Bool_t>& trk_opainter,
    const ROOT::VecOps::RVec<Bool_t>& trk_tsdainter)
{
    if (track < trkmc_nstup.size()) output.set_trkmc_nstup(trkmc_nstup[track]);
    if (track < trkmc_nstdown.size()) output.set_trkmc_nstdown(trkmc_nstdown[track]);
    if (track < trkmc_nipaup.size()) output.set_trkmc_nipaup(trkmc_nipaup[track]);
    if (track < trkmc_nipadown.size()) output.set_trkmc_nipadown(trkmc_nipadown[track]);
    if (track < trk_nstup.size()) output.set_trk_nstup(trk_nstup[track]);
    if (track < trk_nstdown.size()) output.set_trk_nstdown(trk_nstdown[track]);
    if (track < trk_nipaup.size()) output.set_trk_nipaup(trk_nipaup[track]);
    if (track < trk_nipadown.size()) output.set_trk_nipadown(trk_nipadown[track]);
    if (track < trk_opainter.size()) output.set_trk_opainter(trk_opainter[track] ? -2 : 0);
    if (track < trk_tsdainter.size()) output.set_trk_tsdainter(trk_tsdainter[track] ? -2 : 0);
}

// Fill the front/entrance fit quantities. The chosen segment and loop-helix
// record are selected together by the front-segment metadata.
void assignFrontTrackFields(
    mu2e::TrackEvent& output,
    const mu2e::TrkSegInfo& frontSegment,
    const mu2e::LoopHelixInfo& frontLoopHelix,
    const mu2e::SurfaceStepInfo& mcSegment
			    )
{
    const FrontTrackValues trackValues =
        calculateFrontTrackValues(frontSegment, frontLoopHelix);
    output.set_trk_mom_entrance(trackValues.momentum);
    output.set_trkfit_mom(frontSegment.mom);
    output.set_trkfit_pos(frontSegment.pos);
    output.set_mc_trkfit_mom(mcSegment.mom);
    output.set_mc_trkfit_pos(mcSegment.pos);
    output.set_trkfit_entrance_x(frontSegment.pos.X());
    output.set_trkfit_entrance_y(frontSegment.pos.Y());
    output.set_trkfit_entrance_z(frontSegment.pos.Z());
    output.set_trkfit_time(trackValues.time);
    output.set_trkfit_momerr(frontSegment.momerr);
    output.set_mc_trkfit_time(mcSegment.time);

    output.set_loophelix_maxr(frontLoopHelix.maxr);
    output.set_loophelix_rad(frontLoopHelix.rad);
    output.set_loophelix_lam(frontLoopHelix.lam);
    output.set_loophelix_cx(frontLoopHelix.cx);
    output.set_loophelix_cy(frontLoopHelix.cy);
    output.set_loophelix_phi0(frontLoopHelix.phi0);
    output.set_loophelix_t0(frontLoopHelix.t0);
    output.set_loophelix_d0(trackValues.d0);
    output.set_t0err(frontLoopHelix.t0err);

    // Match ConvAna::Track_t::TanDipFront(): use the fitted loop-helix value.
    output.set_loophelix_tanDip(trackValues.tanDip);

    output.set_loophelix_raderr(frontLoopHelix.raderr);
    output.set_loophelix_lamerr(frontLoopHelix.lamerr);
    output.set_loophelix_cxerr(frontLoopHelix.cxerr);
    output.set_loophelix_cyerr(frontLoopHelix.cyerr);
    output.set_loophelix_phi0err(frontLoopHelix.phi0err);
}

// Find the earliest-time segment at the middle (sid 1) and exit (sid 2)
// surfaces, and copy their momentum-related quantities when present.
void assignCenterAndExitFields(
    mu2e::TrackEvent& output,
    const std::vector<mu2e::TrkSegInfo>& segments,
    const std::vector<mu2e::LoopHelixInfo>& loopHelices,
    int nhits)
{
    const std::size_t count =
        std::min(segments.size(), loopHelices.size());

    int middleIndex = -1;
    int exitIndex = -1;

    for (std::size_t i = 0; i < count; ++i) {
        if (segments[i].sid == 1 &&
            (middleIndex < 0 ||
             segments[i].time <
                 segments[static_cast<std::size_t>(middleIndex)].time)) {
            middleIndex = static_cast<int>(i);
        }

        if (segments[i].sid == 2 &&
            (exitIndex < 0 ||
             segments[i].time <
                 segments[static_cast<std::size_t>(exitIndex)].time)) {
            exitIndex = static_cast<int>(i);
        }
    }

    if (middleIndex >= 0) {
        const auto index =
            static_cast<std::size_t>(middleIndex);

        output.set_hit_count(nhits);
        output.set_trk_mom_center(segments[index].mom.R());
        output.set_lh_t0err(loopHelices[index].t0err);
    }

    if (exitIndex >= 0) {
        const auto index =
            static_cast<std::size_t>(exitIndex);

        output.set_trk_mom_exit(segments[index].mom.R());
    }
}

// Validate and assemble one reconstructed-track candidate. A front MC
// segment and a valid reconstructed front segment with loop-helix parameters
// are required.
bool buildTrackEventCandidate(
    std::size_t track,
    const std::vector<std::vector<mu2e::SimInfo>>& trkmcsim,
    const std::vector<std::vector<mu2e::SurfaceStepInfo>>& trksegsmc,
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const std::vector<std::vector<mu2e::LoopHelixInfo>>& loopHelixInfo,
    const mu2e::TrackVetoMetadataTable& metadata,
    const ROOT::VecOps::RVec<Int_t>& nhits,
    const ROOT::VecOps::RVec<Int_t>& nactive,
    const ROOT::VecOps::RVec<Float_t>& trkqual,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    int event_num,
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
    const ROOT::VecOps::RVec<Float_t>& trkpid,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_x,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_y,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_z,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_x,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_y,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_z,
    const ROOT::VecOps::RVec<Int_t>& plane_primary_pdgId,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_primaryE,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_KE,
    const std::vector<bool>& upstream_veto_pass,
    const std::vector<bool>& no_multi_trk_veto_pass,
    mu2e::TrackEvent& output)
{

  // these next two chunks of code:
  // they’re bounds checks ensuring track has an entry in every required input collection before the function indexes them. If any collection is too short, buildTrackEventCandidate returns false, so that candidate is skipped rather than risking an out-of-range access.


  //The first check covers per-track nested data and metadata; 
    if (track >= trkmcsim.size() ||
        track >= trksegsmc.size() ||
        track >= trkSegsInfo.size() ||
        track >= loopHelixInfo.size() ||
        track >= metadata.tracks.size()) {
        return false;
    }

    // the second covers per-track branch arrays such as hit counts, fit values, calorimeter data, and PDG. Optional fields are handled separately with individual bounds checks. 
    if (track >= nhits.size() ||
        track >= nactive.size() ||
        track >= trkqual.size() ||
        track >= trk_status.size() ||
        track >= track_fitcon.size() ||
        track >= track_goodfit.size() ||
        track >= track_nmatactive.size() ||
        track >= track_nnullambig.size() ||
        track >= calo_edep.size() ||
        track >= calo_dt.size() ||
        track >= track_pdg.size() ||
        track >= trkpid.size()) {
        return false;
    }

    // Alias this track's fitted segments, loop-helix parameters, and precomputed metadata for the checks and field extraction below.
    const auto& segments = trkSegsInfo[track];
    const auto& loopHelices = loopHelixInfo[track];
    const auto& trackMetadata = metadata.tracks[track];

    // Skip candidates without a valid front-segment fit, which is required for direction and track-property extraction.
    if (!trackMetadata.front.has_front ||
        trackMetadata.front.index < 0) {
        return false;
    }

    const std::size_t frontIndex =
        static_cast<std::size_t>(trackMetadata.front.index);

    // Skip candidates if the selected front-segment index is invalid in either corresponding data collection.
    if (frontIndex >= segments.size() ||
        frontIndex >= loopHelices.size()) {
        return false;
    }

    if (std::none_of(trksegsmc[track].begin(), trksegsmc[track].end(),
                     [](const mu2e::SurfaceStepInfo& segment) {
                         return segment.sid == mu2e::SurfaceIdDetail::TT_Front;
                     })) {
        return false;
    }

    // get fromt segment and front portion of loop helix
    const auto& frontSegment = segments[frontIndex];
    const auto& frontLoopHelix = loopHelices[frontIndex];

    // Direction metadata comes from the front segment; store it as the legacy
    // integer convention consumed by EventWide2025 (downstream=0, upstream=-1,
    // unknown=-2).
    const bool is_downstream =
        trackMetadata.direction == mu2e::TrackDirection::Downstream;

    const bool is_upstream =
        trackMetadata.direction == mu2e::TrackDirection::Upstream;

    // get MC momentum at front and exit of tracker
    for (const auto& mcSegment : trksegsmc[track]) {
        if (mcSegment.sid == 0) {
            output.set_mc_mom_entrance(mcSegment.mom.R());
        } else if (mcSegment.sid == 2) {
            output.set_mc_mom_exit(mcSegment.mom.R());
        }
    }

    // find primary cosmic parent for track (cosmic ray muon, neutron, proton, the very first parent particle). 
    const mu2e::SimInfo parent =
        findPrimaryParent(trkmcsim[track]);

    // track parent is the particle that made the track
    const mu2e::SimInfo trackParent =
        findTrackParent(trkmcsim[track], false);

    // PDG sign gives electric charge for charged leptons; all other particle
    // hypotheses keep the neutral default.
    const int pdg = track_pdg[track];
    output.set_track_pdg(pdg);

    int charge = 0;
    const int absolutePdg = std::abs(pdg);

    if (absolutePdg == 11 ||
        absolutePdg == 13 ||
        absolutePdg == 15) {
        charge = (pdg > 0) ? -1 : 1;
    }

    output.set_charge(charge);
    output.set_pass_entrance(2); // Mark this candidate as passing; df_pass_entrance keeps tracks with a positive entrance flag. 2 = passing
    output.set_upstream(is_downstream ? 0 : (is_upstream ? -1 : -2));  // Encode direction for downstream selection: 0 = downstream, -1 = upstream, -2 = unknown.

    // Store each precomputed veto decision as 1 (pass) or 0 (veto), if available.
    if (track < upstream_veto_pass.size()) {
        output.set_upstream_veto(
            upstream_veto_pass[track] ? 1 : 0);
    }

    if (track < no_multi_trk_veto_pass.size()) {
        output.set_no_multi_trk_veto(
            no_multi_trk_veto_pass[track] ? 1 : 0);
    }

    output.set_calo_dt(calo_dt[track]);
    output.set_calo_E(calo_edep[track]);
    output.set_trk_status(trk_status[track]);
    output.set_trk_goodfit(track_goodfit[track]);
    output.set_trkpid_score(trkpid[track]);
    output.set_sector_number(sectorNumber); // There are 25 sectors with 83 modules in Run 2. See geometry for this. The sector number is the sector number for the first MC step in simulation
    output.set_event_num(event_num);
    output.set_event_subrun(event_subrun);
    output.set_trkqual(trkqual[track]);
    output.set_trk_nmatactive0(track_nmatactive[track]);
    output.set_trk_fitcon(track_fitcon[track]);

    output.set_sim_matched_hits(trackParent.nhits);
    output.set_sim_active_matched_hits(trackParent.nactive);
    output.set_sim_rank(trackParent.rank);
    output.set_sim_pdg_parent(parent.pdg);
    output.set_sim_pdg_parent_mom(parent.mom.R());
    output.set_sim_pdg_child(trackParent.pdg);
    output.set_sim_startCode(trackParent.startCode);
    output.set_sim_stopCode(trackParent.stopCode);
    output.set_sim_gen(trackParent.gen);

    output.set_sim_parent_x(parent.pos.X());
    output.set_sim_parent_y(parent.pos.Y());
    output.set_sim_parent_z(parent.pos.Z());

    output.set_nactive0(nactive[track]);
    output.set_trk_nnullambig0(track_nnullambig[track]);
    output.set_nhits0(nhits[track]);


    const auto planeFloat =
    [track](const ROOT::VecOps::RVec<Float_t>& values) -> Float_t {
        if (track < values.size() && std::isfinite(values[track]))
            return values[track];

        return std::numeric_limits<Float_t>::quiet_NaN();
    };

    output.set_plane_pos_x(planeFloat(plane_pos_x));
    output.set_plane_pos_y(planeFloat(plane_pos_y));
    output.set_plane_pos_z(planeFloat(plane_pos_z));
    
    output.set_plane_primary_x(planeFloat(plane_primary_x));
    output.set_plane_primary_y(planeFloat(plane_primary_y));
    output.set_plane_primary_z(planeFloat(plane_primary_z));
    
    // Integer PDG IDs cannot store NaN; zero means unavailable.
    output.set_plane_pdgId(
			   track < plane_primary_pdgId.size()
			   ? plane_primary_pdgId[track]
			   : 0);
    
    output.set_plane_primaryE(planeFloat(plane_primary_primaryE));
    output.set_plane_KE(planeFloat(plane_primary_KE));
    
    // Copy the selected front segment's fit and loop-helix parameters into the candidate.
    for (const auto& mcSegment : trksegsmc[track]) {
      if (mcSegment.sid == 0) {
        assignFrontTrackFields(
			       output,
			       frontSegment,
			       frontLoopHelix,
			       mcSegment);
      }
    }

    // Add momentum and timing information from the middle and exit segments when available.
    assignCenterAndExitFields(
        output,
        segments,
        loopHelices,
        nhits[track]);

    // Populate optional tracker and MC hit-count/intersection fields when their inputs contain this track.
    assignOptionalTrackFields(
        output,
        track,
        trkmc_nstup,
        trkmc_nstdown,
        trkmc_nipaup,
        trkmc_nipadown,
        trk_nstup,
        trk_nstdown,
        trk_nipaup,
        trk_nipadown,
        trk_opainter,
	trk_tsdainter);

    // Check whether any fitted segment reaches the ST boundary and store the result on the candidate.
    const bool st_boundary =
      track_has_st_boundary(segments);

    output.set_st_boundary(st_boundary);
    
    return true;
}

} // namespace

// Build one compact metadata record per track for veto calculations. The
// front-segment cache supplies direction and time; quality is available only
// when both quality-input arrays cover every track.
TrackVetoMetadataTable build_track_veto_metadata(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit)
{
    TrackVetoMetadataTable table;

    const std::size_t trackCount = trkSegsInfo.size();

    // Mark quality metadata usable only when both inputs cover every track.
    table.has_complete_quality_inputs =
        trk_status.size() >= trackCount &&
        track_goodfit.size() >= trackCount;

    // Allocate one metadata entry for each reconstructed track.
    table.tracks.resize(trackCount);

    // Cache each track's front-segment data, infer its direction from front pz when available,
    // and compute its good-fit status only when the quality inputs cover all tracks.
    for (std::size_t track = 0; track < trackCount; ++track) {
        auto& metadata = table.tracks[track];

        metadata.front =
            makeFrontSegmentCache(trkSegsInfo[track]);

        if (metadata.front.has_front) {
            metadata.direction =
                classify_track_direction_from_pz(
                    metadata.front.pz);
        }

        if (table.has_complete_quality_inputs) {
            metadata.good =
                is_good_track(
                    trk_status[track],
                    track_goodfit[track]);
        }
    }

    return table;
}

// Mark downstream, good-fit tracks as failing when a distinct good-fit upstream
// track arrives earlier by an amount in [dt_min_ns, dt_max_ns] (40--110 ns in
// the event builders). Incomplete quality inputs leave every flag passing.
std::vector<bool> compute_upstream_veto_per_track(
    const TrackVetoMetadataTable& metadata,
    float dt_min_ns,
    float dt_max_ns)
{
    const std::size_t trackCount =
        metadata.tracks.size();

    std::vector<bool> pass(trackCount, true);

    if (!metadata.has_complete_quality_inputs) {
        return pass;
    }

    for (std::size_t target = 0;
         target < trackCount;
         ++target) {
        const auto& targetMetadata =
            metadata.tracks[target];

        const bool validTargetTime =
            targetMetadata.front.has_front &&
            std::isfinite(targetMetadata.front.time);

        const bool isTarget =
            targetMetadata.direction ==
                TrackDirection::Downstream &&
            targetMetadata.good &&
            validTargetTime;

        if (!isTarget) {
            continue;
        }

        for (std::size_t partner = 0;
             partner < trackCount;
             ++partner) {
            if (partner == target) {
                continue;
            }

            const auto& partnerMetadata =
                metadata.tracks[partner];

            const bool validPartnerTime =
                partnerMetadata.front.has_front &&
                std::isfinite(partnerMetadata.front.time);

            const bool isPartner =
                partnerMetadata.direction ==
                    TrackDirection::Upstream &&
                partnerMetadata.good &&
                validPartnerTime;

            if (!isPartner) {
                continue;
            }

            const float dt =
                targetMetadata.front.time -
                partnerMetadata.front.time;

            // Inclusive bounds are intentional: candidates exactly on either
            // time-window edge are vetoed.
            if (dt >= dt_min_ns &&
                dt <= dt_max_ns) {
                pass[target] = false;
                break;
            }
        }
    }

    return pass;
}

// Convenience overload: build shared metadata from raw segments/status arrays,
// then delegate to the metadata-based upstream-veto implementation.
std::vector<bool> compute_upstream_veto_per_track(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit,
    float dt_min_ns,
    float dt_max_ns)
{
    const auto metadata =
        build_track_veto_metadata(
            trkSegsInfo,
            trk_status,
            track_goodfit);

    return compute_upstream_veto_per_track(
        metadata,
        dt_min_ns,
        dt_max_ns);
}

// For minus-sign analysis, reject a good target track if another good
// downstream electron has a front time within the symmetric time window.
// The target itself is excluded; disabled analysis or incomplete inputs pass.
std::vector<bool> compute_no_multi_trk_veto_per_track(
    const TrackVetoMetadataTable& metadata,
    const ROOT::VecOps::RVec<Int_t>& track_pdg,
    bool is_minus_sign_analysis,
    float dt_threshold_ns)
{
    const std::size_t trackCount =
        metadata.tracks.size();

    std::vector<bool> pass(trackCount, true);

    if (!is_minus_sign_analysis ||
        !metadata.has_complete_quality_inputs ||
        track_pdg.size() < trackCount) {
        return pass;
    }

    for (std::size_t target = 0;
         target < trackCount;
         ++target) {
        const auto& targetMetadata =
            metadata.tracks[target];

        const bool validTarget =
            targetMetadata.good &&
            targetMetadata.front.has_front &&
            std::isfinite(targetMetadata.front.time);

        if (!validTarget) {
            continue;
        }

        for (std::size_t partner = 0;
             partner < trackCount;
             ++partner) {
            if (partner == target) {
                continue;
            }

            const auto& partnerMetadata =
                metadata.tracks[partner];

            const bool validPartner =
                partnerMetadata.good &&
                partnerMetadata.front.has_front &&
                std::isfinite(partnerMetadata.front.time);

            const bool downstreamElectron =
                std::abs(track_pdg[partner]) == 11 &&
                partnerMetadata.direction ==
                    TrackDirection::Downstream;

            if (!validPartner ||
                !downstreamElectron) {
                continue;
            }

            const float dt =
                targetMetadata.front.time -
                partnerMetadata.front.time;

            // The threshold is inclusive and symmetric in time.
            if (std::fabs(dt) <= dt_threshold_ns) {
                pass[target] = false;
                break;
            }
        }
    }

    return pass;
}

// Convenience overload for callers that have raw per-track segment and
// quality arrays rather than a precomputed metadata table.
std::vector<bool> compute_no_multi_trk_veto_per_track(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& track_pdg,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit,
    bool is_minus_sign_analysis,
    float dt_threshold_ns)
{
    const auto metadata =
        build_track_veto_metadata(
            trkSegsInfo,
            trk_status,
            track_goodfit);

    return compute_no_multi_trk_veto_per_track(
        metadata,
        track_pdg,
        is_minus_sign_analysis,
        dt_threshold_ns);
}

// Construct TrackEvent objects for truth-oriented processing. Candidate
// assembly and veto metadata are shared with makeTrackEvent; this variant uses
// a zero-valued PID input and parallelizes tracks within the event via TBB.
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
    const ROOT::VecOps::RVec<Bool_t>& trk_opainter,
    const ROOT::VecOps::RVec<Bool_t>& trk_tsdainter,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_x,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_y,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_z,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_x,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_y,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_z,
    const ROOT::VecOps::RVec<Int_t>& plane_primary_pdgId,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_primaryE,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_KE
						  )
{
    gErrorIgnoreLevel = kError;

    std::vector<mu2e::TrackEvent> trackEvents;

    if (!compatibleOuterTrackSizes(
            trkmcsim,
            trksegsmc,
            trkSegsInfo,
            loopHelixInfo)) {
        std::cout
            << "event mismatch. event num = "
            << event_num
            << " event subrun = "
            << event_subrun
            << std::endl;

        return trackEvents;
    }

    const auto metadata =
        build_track_veto_metadata(
            trkSegsInfo,
            trk_status,
            track_goodfit);

    const auto upstream_veto_pass =
        compute_upstream_veto_per_track(
            metadata,
            40.0f,
            110.0f);

    const auto no_multi_trk_veto_pass =
        compute_no_multi_trk_veto_per_track(
            metadata,
            track_pdg,
            true,
            150.0f);

    // Each TBB worker accumulates into its own vector; merge those vectors only
    // after parallel construction to avoid concurrent writes to trackEvents.
    const ROOT::VecOps::RVec<Float_t> truthTrkPid(
        trkSegsInfo.size(),
        0.0f);

    tbb::enumerable_thread_specific<
        std::vector<mu2e::TrackEvent>>
        threadLocal;

    tbb::parallel_for(
        tbb::blocked_range<std::size_t>(
            0,
            trkSegsInfo.size()),
        [&](const tbb::blocked_range<std::size_t>& range) {
            auto& localEvents = threadLocal.local();
            localEvents.reserve(
                localEvents.size() + range.size());

            for (std::size_t track = range.begin();
                 track < range.end();
                 ++track) {
                mu2e::TrackEvent candidate;

                if (!buildTrackEventCandidate(
                        track,
                        trkmcsim,
                        trksegsmc,
                        trkSegsInfo,
                        loopHelixInfo,
                        metadata,
                        nhits,
                        nactive,
                        trkqual,
                        trk_status,
                        event_num,
                        event_subrun,
                        track_pdg,
                        sectorNumber,
                        track_fitcon,
                        track_goodfit,
                        track_nmatactive,
                        track_nnullambig,
                        calo_edep,
                        calo_dt,
                        trkmc_nstup,
                        trkmc_nstdown,
                        trkmc_nipaup,
                        trkmc_nipadown,
                        trk_nstup,
                        trk_nstdown,
                        trk_nipaup,
                        trk_nipadown,
                        trk_opainter,
			trk_tsdainter,
                        truthTrkPid,
			plane_pos_x,
			plane_pos_y,
			plane_pos_z,
			plane_primary_x,
			plane_primary_y,
			plane_primary_z,
			plane_primary_pdgId,
			plane_primary_primaryE,
			plane_primary_KE,
                        upstream_veto_pass,
                        no_multi_trk_veto_pass,
                        candidate)) {
                    continue;
                }

                localEvents.emplace_back(
                    std::move(candidate));
            }
        });

    std::size_t totalSize = 0;

    for (const auto& local : threadLocal) {
        totalSize += local.size();
    }

    trackEvents.reserve(totalSize);

    for (auto& local : threadLocal) {
        trackEvents.insert(
            trackEvents.end(),
            std::make_move_iterator(local.begin()),
            std::make_move_iterator(local.end()));
    }

    return trackEvents;
}

// Construct all valid TrackEvent candidates for one event. The outer
// collections must agree in size; malformed candidates are skipped, not
// represented by placeholders. Veto flags are computed across the full event
// before candidate objects are assembled.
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
    const ROOT::VecOps::RVec<Bool_t>& trk_tsdainter,
    const ROOT::VecOps::RVec<Float_t>& trkpid,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_x,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_y,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_z,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_x,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_y,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_z,
    const ROOT::VecOps::RVec<Int_t>& plane_primary_pdgId,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_primaryE,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_KE)
{
    gErrorIgnoreLevel = kError;

    std::vector<mu2e::TrackEvent> trackEvents;

    if (!compatibleOuterTrackSizes(
            trkmcsim,
            trksegsmc,
            trkSegsInfo,
            loopHelixInfo)) {
        std::cout
            << "size mismatch. event = "
            << event_num
            << ", subrun = "
            << event_subrun
            << std::endl;

        return trackEvents;
    }

    const auto metadata =
        build_track_veto_metadata(
            trkSegsInfo,
            trk_status,
            track_goodfit);

    const auto upstream_veto_pass =
        compute_upstream_veto_per_track(
            metadata,
            40.0f,
            110.0f);

    const auto no_multi_trk_veto_pass =
        compute_no_multi_trk_veto_per_track(
            metadata,
            track_pdg,
            true,
            150.0f);

    // This function is called from EventWide2025's per-event RDataFrame Define.
    // Let ROOT own parallelism across events when implicit MT is enabled;
    // otherwise parallelize tracks inside this event with TBB.
    tbb::enumerable_thread_specific<
      std::vector<mu2e::TrackEvent>>
      threadLocal;
    
    const auto build_one_track =
      [&](std::size_t track,
          std::vector<mu2e::TrackEvent>& destination) {
        mu2e::TrackEvent candidate;
	
        if (!buildTrackEventCandidate(
				      track,
				      trkmcsim,
				      trksegsmc,
				      trkSegsInfo,
				      loopHelixInfo,
				      metadata,
				      nhits,
				      nactive,
				      trkqual,
				      trk_status,
				      event_num,
				      event_subrun,
				      track_pdg,
				      sectorNumber,
				      track_fitcon,
				      track_goodfit,
				      track_nmatactive,
				      track_nnullambig,
				      calo_edep,
				      calo_dt,
				      trkmc_nstup,
				      trkmc_nstdown,
				      trkmc_nipaup,
				      trkmc_nipadown,
				      trk_nstup,
				      trk_nstdown,
				      trk_nipaup,
				      trk_nipadown,
				      trk_opainter,
				      trk_tsdainter,
				      trkpid,
				      plane_pos_x,
				      plane_pos_y,
				      plane_pos_z,
				      plane_primary_x,
				      plane_primary_y,
				      plane_primary_z,
				      plane_primary_pdgId,
				      plane_primary_primaryE,
				      plane_primary_KE,
				      upstream_veto_pass,
				      no_multi_trk_veto_pass,
				      candidate)) {
          return;
        }

        destination.emplace_back(
				 std::move(candidate));
      };

    /*
     * EventWide2025 is called inside ROOT RDataFrame.
     *
     * When ROOT implicit MT is enabled, ROOT is already parallelizing
     * over events. Do not launch another TBB parallel_for inside each
     * event, because that causes nested parallelism and CPU oversubscription.
     */
    if (ROOT::IsImplicitMTEnabled()) {
      auto& localEvents = threadLocal.local();
      
      localEvents.reserve(
			  localEvents.size() + trkSegsInfo.size());
      
      for (std::size_t track = 0;
	   track < trkSegsInfo.size();
	   ++track) {
	build_one_track(track, localEvents);
      }
    } else {
      /*
       * If ROOT IMT is disabled, use TBB to parallelize tracks
       * within the event.
       */
      tbb::parallel_for(
			tbb::blocked_range<std::size_t>(
							0,
							trkSegsInfo.size()),
			[&](const tbb::blocked_range<std::size_t>& range) {
			  auto& localEvents = threadLocal.local();
			  
			  localEvents.reserve(
					      localEvents.size() + range.size());

			  for (std::size_t track = range.begin();
			       track < range.end();
			       ++track) {
			    build_one_track(track, localEvents);
			  }
			});
    }
    
    
    std::size_t totalSize = 0;
    
    for (const auto& local : threadLocal) {
      totalSize += local.size();
    }
    
    trackEvents.reserve(totalSize);
    
    for (auto& local : threadLocal) {
        trackEvents.insert(
            trackEvents.end(),
            std::make_move_iterator(local.begin()),
            std::make_move_iterator(local.end()));
    }

    return trackEvents;
}

// Return the CRV coincidence whose time is closest to the expected 48.2 ns
// offset before the fitted track time; an empty input yields a default record.
mu2e::CrvHitInfoReco find_trigger_crvcoinc(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time)
{
    if (crvcoincs.empty()) {
        return mu2e::CrvHitInfoReco{};
    }

    return *std::min_element(
        crvcoincs.begin(),
        crvcoincs.end(),
        [trkfit_time](
            const mu2e::CrvHitInfoReco& a,
            const mu2e::CrvHitInfoReco& b) {
            return std::fabs(
                       (trkfit_time - a.time) - 48.2f) <
                   std::fabs(
                       (trkfit_time - b.time) - 48.2f);
        });
}

// Return the coincidence nearest in absolute time to the track fit. Unlike
// set_crv_min_dT, this does not restrict the hit to an earlier time.
mu2e::CrvHitInfoReco min_dT_coincidence_sort(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time)
{
    if (crvcoincs.empty()) {
        return mu2e::CrvHitInfoReco{};
    }

    return *std::min_element(
        crvcoincs.begin(),
        crvcoincs.end(),
        [trkfit_time](
            const mu2e::CrvHitInfoReco& a,
            const mu2e::CrvHitInfoReco& b) {
            return std::fabs(trkfit_time - a.time) <
                   std::fabs(trkfit_time - b.time);
        });
}

// Same expected-offset choice as find_trigger_crvcoinc, retained as a sorting
// helper for callers using the older helper name.
mu2e::CrvHitInfoReco trigger_coincidence_sort(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time)
{
    if (crvcoincs.empty()) {
        return mu2e::CrvHitInfoReco{};
    }

    return *std::min_element(
        crvcoincs.begin(),
        crvcoincs.end(),
        [trkfit_time](
            const mu2e::CrvHitInfoReco& a,
            const mu2e::CrvHitInfoReco& b) {
            return std::fabs(
                       (trkfit_time - a.time) - 48.2f) <
                   std::fabs(
                       (trkfit_time - b.time) - 48.2f);
        });
}

// Select the coincidence with the largest reconstructed y position.
mu2e::CrvHitInfoReco ymax_coincidence_sort(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs)
{
    if (crvcoincs.empty()) {
        return mu2e::CrvHitInfoReco{};
    }

    return *std::max_element(
        crvcoincs.begin(),
        crvcoincs.end(),
        [](const mu2e::CrvHitInfoReco& a,
           const mu2e::CrvHitInfoReco& b) {
            return a.pos.Y() < b.pos.Y();
        });
}

// Compare the PE response on the two bar sides using the sector-specific
// order statistic: the second-lowest PE in most sectors and the minimum in
// the remaining geometries (including one z-dependent sector-3 region).
float findCRVPEThresholdCompare(
    const mu2e::CrvHitInfoReco& crvcoinc)
{
    float pes_side0[4] = {};
    float pes_side1[4] = {};

    for (int layer = 0; layer < 4; ++layer) {
        const int index =
            layer * mu2e::CRVId::nSidesPerBar;

        pes_side0[layer] =
            crvcoinc.sidePEsPerLayer[index];

        pes_side1[layer] =
            crvcoinc.sidePEsPerLayer[index + 1];
    }

    std::nth_element(
        pes_side0,
        pes_side0 + 1,
        pes_side0 + 4);

    std::nth_element(
        pes_side1,
        pes_side1 + 1,
        pes_side1 + 4);

    const int sector_type = crvcoinc.sectorType;

    if (sector_type == 1 ||
        sector_type == 2 ||
        sector_type == 9) {
        return std::max(
            pes_side0[1],
            pes_side1[1]);
    }

    if (sector_type == 3) {
        const float z = crvcoinc.pos.Z();

        if (z > -12351.1f &&
            z < -9867.1f) {
            return std::max(
                pes_side0[0],
                pes_side1[0]);
        }

        return std::max(
            pes_side0[1],
            pes_side1[1]);
    }

    return std::max(
        pes_side0[0],
        pes_side1[0]);
}

// Diagnostic helper that prints four-layer PE values for each side after
// partitioning around the second-lowest value; the arrays are not fully sorted.
void printPEsPerLayer(
    const mu2e::CrvHitInfoReco& crvcoinc)
{
    float pes_side0[4] = {};
    float pes_side1[4] = {};

    for (int layer = 0; layer < 4; ++layer) {
        const int index =
            layer * mu2e::CRVId::nSidesPerBar;

        pes_side0[layer] =
            crvcoinc.sidePEsPerLayer[index];

        pes_side1[layer] =
            crvcoinc.sidePEsPerLayer[index + 1];
    }

    std::nth_element(
        pes_side0,
        pes_side0 + 1,
        pes_side0 + 4);

    std::nth_element(
        pes_side1,
        pes_side1 + 1,
        pes_side1 + 4);

    std::cout
        << "PEsPerLayerSide0 = [ "
        << pes_side0[0]
        << ", "
        << pes_side0[1]
        << ", "
        << pes_side0[2]
        << ", "
        << pes_side0[3]
        << " ]"
        << std::endl;

    std::cout
        << "PEsPerLayerSide1 = [ "
        << pes_side1[0]
        << ", "
        << pes_side1[1]
        << ", "
        << pes_side1[2]
        << ", "
        << pes_side1[3]
        << " ]"
        << std::endl;
}

// Select the coincidence nearest the expected 48.2 ns timing offset, store
// track-fit time minus coincidence time, and return that signed difference.
// The sentinel -9999 is returned when there are no coincidences.
float set_crv_min_dT_to_mid_dT_dist(
    mu2e::TrackEvent& trackEvent,
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time)
{
  if (crvcoincs.empty()) {
    return -9999.0f;
  }


  const auto minimum =
    std::min_element(
		     crvcoincs.begin(),
		     crvcoincs.end(),
		     [trkfit_time](
				   const mu2e::CrvHitInfoReco& a,
				   const mu2e::CrvHitInfoReco& b) {
		       return std::fabs(
					(trkfit_time - a.time) - 48.2f) <
			 std::fabs(
				   (trkfit_time - b.time) - 48.2f);
		     });
  
  const float delta_time =
    trkfit_time - minimum->time;
  
  trackEvent.set_min_dT(delta_time);

  return delta_time;
}

// Store and return the smallest strictly positive (track time - CRV time).
// Coincidences at or after the track time are ignored; no earlier hit yields
// the -9999 sentinel.
float set_crv_min_dT(
    mu2e::TrackEvent& trackEvent,
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time)
{
    float best = std::numeric_limits<float>::infinity();

    for (const auto& c : crvcoincs) {
        const float dt = trkfit_time - c.time;
        if (dt > 0.0f && dt < best) {
            best = dt;
        }
    }

    if (!std::isfinite(best)) {
        trackEvent.set_min_dT(-9999.0f);
        return -9999.0f;
    }

    trackEvent.set_min_dT(best);
    return best;
}


// Select by smallest absolute time difference, but store and return the signed
// track-time minus coincidence-time value. Empty input returns -9999.
float set_crv_absolute_min_dT(
			      mu2e::TrackEvent& trackEvent,
			      const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time)
{
  if (crvcoincs.empty()) {
    return -9999.0f;
  }
  
  const auto minimum =
    std::min_element(
		     crvcoincs.begin(),
		     crvcoincs.end(),
		     [trkfit_time](
				   const mu2e::CrvHitInfoReco& a,
				   const mu2e::CrvHitInfoReco& b) {
		       return std::fabs(
					trkfit_time - a.time) <
			 std::fabs(
				   trkfit_time - b.time);
		     });
  
  const float delta_time =
    trkfit_time - minimum->time;
  
  trackEvent.set_absolute_min_dT(delta_time);
  
  return delta_time;
}

// Package the four PE values from each CRV bar side into a one-entry map;
// this shape is retained for compatibility with existing callers.
std::map<std::array<float, 4>, std::array<float, 4>>
find_PEsPerLayer(
    mu2e::CrvHitInfoReco crvcoinc)
{
    std::map<
        std::array<float, 4>,
        std::array<float, 4>>
        pe_map;

    std::array<float, 4> side0 = {
        0.0f,
        0.0f,
        0.0f,
        0.0f
    };

    std::array<float, 4> side1 = {
        0.0f,
        0.0f,
        0.0f,
        0.0f
    };

    for (int side = 0;
         side < mu2e::CRVId::nSidesPerBar;
         ++side) {
        for (int layer = 0;
             layer < mu2e::CRVId::nLayers;
             ++layer) {
            const int index =
                layer * mu2e::CRVId::nSidesPerBar +
                side;

            const float pe =
                crvcoinc.sidePEsPerLayer[index];

            if (side == 0) {
                side0[layer] = pe;
            } else {
                side1[layer] = pe;
            }
        }
    }

    pe_map.emplace(side0, side1);

    return pe_map;
}

} // namespace mu2e
