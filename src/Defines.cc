/*
 * File: Defines.cc
 *
 * Author: Natalie Harrison
 * Cleanup and annotation: GitHub Copilot
 *
 * Purpose:
 *   Implement track-candidate construction, track-based vetoes, and
 *   cosmic-ray-veto (CRV) coincidence utilities.
 *
 * Organization:
 *   1. Internal track-construction helpers
 *   2. Shared track-veto metadata
 *   3. Upstream-track veto
 *   4. Multi-track veto
 *   5. Truth and reconstructed track-event construction
 *   6. CRV coincidence selection
 *   7. CRV photoelectron utilities
 *   8. Track-to-CRV timing utilities
 *
 * Conventions:
 *   - A veto result of true means the track PASSES the veto.
 *   - Stored TrackEvent veto flags use 1 = pass and 0 = fail.
 *   - Track-veto time differences use front-segment times.
 *   - The upstream veto uses a signed time difference.
 *   - The multi-track veto uses an absolute time difference.
 *
 * Header requirements:
 *   Defines.hh must provide the project types and function declarations
 *   used below, including TrackEvent, TrackVetoMetadataTable,
 *   TrackDirection, and the track/CRV helper declarations.
 *
 *   Non-inline implementations belong in this file, not in Defines.hh.
 */

#include "Defines.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <utility>
#include <vector>

#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>

#include "ROOT/RDataFrame.hxx"
#include "ROOT/RVec.hxx"
#include "TError.h"

namespace mu2e {

namespace {

// ============================================================================
// 1. Internal track-construction helpers
// ============================================================================

// These collections are indexed by the same outer track index.
// Reject construction if their outer dimensions disagree.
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

// Copy optional per-track fields only when an entry exists.
//
// Preserve the existing intersection-flag encoding:
//   input true  -> stored value -2
//   input false -> stored value  0
//
// Missing entries leave the corresponding TrackEvent field unchanged.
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
    if (track < trkmc_nstup.size()) {
        output.set_trkmc_nstup(trkmc_nstup[track]);
    }
    if (track < trkmc_nstdown.size()) {
        output.set_trkmc_nstdown(trkmc_nstdown[track]);
    }
    if (track < trkmc_nipaup.size()) {
        output.set_trkmc_nipaup(trkmc_nipaup[track]);
    }
    if (track < trkmc_nipadown.size()) {
        output.set_trkmc_nipadown(trkmc_nipadown[track]);
    }

    if (track < trk_nstup.size()) {
        output.set_trk_nstup(trk_nstup[track]);
    }
    if (track < trk_nstdown.size()) {
        output.set_trk_nstdown(trk_nstdown[track]);
    }
    if (track < trk_nipaup.size()) {
        output.set_trk_nipaup(trk_nipaup[track]);
    }
    if (track < trk_nipadown.size()) {
        output.set_trk_nipadown(trk_nipadown[track]);
    }

    if (track < trk_opainter.size()) {
        output.set_trk_opainter(trk_opainter[track] ? -2 : 0);
    }
    if (track < trk_tsdainter.size()) {
        output.set_trk_tsdainter(trk_tsdainter[track] ? -2 : 0);
    }
}

// Fill reconstructed entrance quantities from the selected front segment
// and its corresponding loop-helix parameters.
void assignFrontTrackFields(
    mu2e::TrackEvent& output,
    const mu2e::TrkSegInfo& frontSegment,
    const mu2e::LoopHelixInfo& frontLoopHelix,
    const mu2e::SurfaceStepInfo& mcSegment
			    )
{
    // Reconstructed momentum, position, and time at the entrance.
    output.set_trk_mom_entrance(frontSegment.mom.R());
    output.set_trkfit_mom(frontSegment.mom);
    output.set_trkfit_pos(frontSegment.pos);
    output.set_mc_trkfit_mom(mcSegment.mom);
    output.set_mc_trkfit_pos(mcSegment.pos);
    output.set_trkfit_entrance_x(frontSegment.pos.X());
    output.set_trkfit_entrance_y(frontSegment.pos.Y());
    output.set_trkfit_entrance_z(frontSegment.pos.Z());
    output.set_trkfit_time(frontSegment.time);
    output.set_trkfit_momerr(frontSegment.momerr);
    output.set_mc_trkfit_time(mcSegment.time);
    //output.set_mc_trkfit_momerr(mcSegment.momerr);
    
    // Fitted loop-helix parameters.
    output.set_loophelix_maxr(frontLoopHelix.maxr);
    output.set_loophelix_rad(frontLoopHelix.rad);
    output.set_loophelix_lam(frontLoopHelix.lam);
    output.set_loophelix_cx(frontLoopHelix.cx);
    output.set_loophelix_cy(frontLoopHelix.cy);
    output.set_loophelix_phi0(frontLoopHelix.phi0);
    output.set_loophelix_t0(frontLoopHelix.t0);
    output.set_loophelix_d0(frontLoopHelix.d0);
    output.set_t0err(frontLoopHelix.t0err);

    // Match ConvAna::Track_t::TanDipFront(): use the fitted value.
    output.set_loophelix_tanDip(frontLoopHelix.tanDip);

    // Loop-helix parameter uncertainties.
    output.set_loophelix_raderr(frontLoopHelix.raderr);
    output.set_loophelix_lamerr(frontLoopHelix.lamerr);
    output.set_loophelix_cxerr(frontLoopHelix.cxerr);
    output.set_loophelix_cyerr(frontLoopHelix.cyerr);
    output.set_loophelix_phi0err(frontLoopHelix.phi0err);
}

// Select the earliest-time center and exit segments.
//
// Surface identifiers used by this implementation:
//   sid == 1: center
//   sid == 2: exit
//
// Search only indices shared by the segment and loop-helix collections.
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
        const auto index = static_cast<std::size_t>(middleIndex);

        output.set_hit_count(nhits);
        output.set_trk_mom_center(segments[index].mom.R());
        output.set_lh_t0err(loopHelices[index].t0err);
    }

    if (exitIndex >= 0) {
        const auto index = static_cast<std::size_t>(exitIndex);
        output.set_trk_mom_exit(segments[index].mom.R());
    }
}

// Construct one TrackEvent from an original input-track index.
//
// Returns false if required inputs or a usable front segment are missing.
// Optional fields are copied separately with individual bounds checks.
//
// Veto decisions are supplied by the caller, so they are not recomputed
// during candidate construction.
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
    const std::vector<bool>& upstream_veto_pass,
    const std::vector<bool>& no_multi_trk_veto_pass,
    mu2e::TrackEvent& output)
{
    // Check track-indexed object collections.
    if (track >= trkmcsim.size() ||
        track >= trksegsmc.size() ||
        track >= trkSegsInfo.size() ||
        track >= loopHelixInfo.size() ||
        track >= metadata.tracks.size()) {
        return false;
    }

    // Check all required scalar-per-track collections.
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

    const auto& segments = trkSegsInfo[track];
    const auto& loopHelices = loopHelixInfo[track];
    const auto& trackMetadata = metadata.tracks[track];

    if (!trackMetadata.front.has_front ||
        trackMetadata.front.index < 0) {
        return false;
    }

    const auto frontIndex =
      static_cast<std::size_t>(trackMetadata.front.index);

    
    if (frontIndex >= segments.size() ||
        frontIndex >= loopHelices.size()) {
        return false;
    }

    const auto& frontSegment = segments[frontIndex];
    const auto& frontLoopHelix = loopHelices[frontIndex];

    const bool is_downstream =
        trackMetadata.direction == mu2e::TrackDirection::Downstream;

    const bool is_upstream =
        trackMetadata.direction == mu2e::TrackDirection::Upstream;

    // MC entrance and exit momenta.
    // Preserve existing behavior: if a surface appears more than once,
    // the last matching MC segment supplies its stored momentum.
    for (const auto& mcSegment : trksegsmc[track]) {
        if (mcSegment.sid == 0) {
            output.set_mc_mom_entrance(mcSegment.mom.R());
        } else if (mcSegment.sid == 2) {
            output.set_mc_mom_exit(mcSegment.mom.R());
        }
    }

    const mu2e::SimInfo parent =
        findPrimaryParent(trkmcsim[track]);

    const mu2e::SimInfo trackParent =
        findTrackParent(trkmcsim[track], false);

    // Infer charge for the supported charged-lepton PDG hypotheses.
    const int pdg = track_pdg[track];
    const int absolutePdg = std::abs(pdg);

    int charge = 0;
    if (absolutePdg == 11 ||
        absolutePdg == 13 ||
        absolutePdg == 15) {
        charge = (pdg > 0) ? -1 : 1;
    }

    output.set_track_pdg(pdg);
    output.set_charge(charge);
    output.set_pass_entrance(2);

    // Preserve the existing direction encoding:
    //   downstream = 0, upstream = -1, other/unknown = -2.
    output.set_upstream(is_downstream ? 0 : (is_upstream ? -1 : -2));

    // Store precomputed veto decisions as integer pass flags.
    if (track < upstream_veto_pass.size()) {
        output.set_upstream_veto(upstream_veto_pass[track] ? 1 : 0);
    }

    if (track < no_multi_trk_veto_pass.size()) {
        output.set_no_multi_trk_veto(
            no_multi_trk_veto_pass[track] ? 1 : 0);
    }

    // Reconstructed quality, calorimeter, and event information.
    output.set_calo_dt(calo_dt[track]);
    output.set_calo_E(calo_edep[track]);
    output.set_trk_status(trk_status[track]);
    output.set_trk_goodfit(track_goodfit[track]);
    output.set_trkpid_score(trkpid[track]);
    output.set_sector_number(sectorNumber);
    output.set_event_num(event_num);
    output.set_event_subrun(event_subrun);
    output.set_trkqual(trkqual[track]);
    output.set_trk_nmatactive0(track_nmatactive[track]);
    output.set_trk_fitcon(track_fitcon[track]);
    output.set_nactive0(nactive[track]);
    output.set_trk_nnullambig0(track_nnullambig[track]);
    output.set_nhits0(nhits[track]);

    // MC ancestry and track-matching information.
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


    for (const auto& mcSegment : trksegsmc[track]) {
        if (mcSegment.sid == 0) {
	  assignFrontTrackFields(output, frontSegment, frontLoopHelix, mcSegment);
	}
    }
    
    assignCenterAndExitFields(
        output,
        segments,
        loopHelices,
        nhits[track]);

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

    output.set_st_boundary(track_has_st_boundary(segments));

    return true;
}

} // namespace

// ============================================================================
// 2. Shared track-veto metadata
// ============================================================================

// Cache front-segment information, track direction, and quality once
// for use by both veto algorithms.
//
// Quality inputs are considered complete only when they cover every
// track in trkSegsInfo.
TrackVetoMetadataTable build_track_veto_metadata(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit)
{
    TrackVetoMetadataTable table;
    const std::size_t trackCount = trkSegsInfo.size();

    table.has_complete_quality_inputs =
        trk_status.size() >= trackCount &&
        track_goodfit.size() >= trackCount;

    table.tracks.resize(trackCount);

    for (std::size_t track = 0; track < trackCount; ++track) {
        auto& metadata = table.tracks[track];

        metadata.front = makeFrontSegmentCache(trkSegsInfo[track]);

        if (metadata.front.has_front) {
            metadata.direction =
                classify_track_direction_from_pz(metadata.front.pz);
        }

        if (table.has_complete_quality_inputs) {
            metadata.good =
                is_good_track(trk_status[track], track_goodfit[track]);
        }
    }

    return table;
}

// ============================================================================
// 3. Upstream-track veto
// ============================================================================

// Veto a good downstream target when another good upstream track has:
//
//   dt_min_ns <= t_target - t_partner <= dt_max_ns
//
// Both front-segment times must be finite. The bounds are inclusive.
//
// Important:
//   - This is a SIGNED time window, not an absolute-time comparison.
//   - No partner PDG requirement is imposed here.
//   - Missing quality inputs produce an all-pass result.
//   - Tracks ineligible as targets retain their initial pass value.
std::vector<bool> compute_upstream_veto_per_track(
    const TrackVetoMetadataTable& metadata,
    float dt_min_ns,
    float dt_max_ns)
{
    const std::size_t trackCount = metadata.tracks.size();
    std::vector<bool> pass(trackCount, true);

    if (!metadata.has_complete_quality_inputs) {
        return pass;
    }

    for (std::size_t target = 0; target < trackCount; ++target) {
        const auto& targetMetadata = metadata.tracks[target];

        const bool validTargetTime =
            targetMetadata.front.has_front &&
            std::isfinite(targetMetadata.front.time);

        const bool isTarget =
            targetMetadata.direction == TrackDirection::Downstream &&
            targetMetadata.good &&
            validTargetTime;

        if (!isTarget) {
            continue;
        }

        for (std::size_t partner = 0; partner < trackCount; ++partner) {
            if (partner == target) {
                continue;
            }

            const auto& partnerMetadata = metadata.tracks[partner];

            const bool validPartnerTime =
                partnerMetadata.front.has_front &&
                std::isfinite(partnerMetadata.front.time);

            const bool isPartner =
                partnerMetadata.direction == TrackDirection::Upstream &&
                partnerMetadata.good &&
                validPartnerTime;

            if (!isPartner) {
                continue;
            }

            const float dt =
                targetMetadata.front.time - partnerMetadata.front.time;

            if (dt >= dt_min_ns && dt <= dt_max_ns) {
                pass[target] = false;
                break;
            }
        }
    }

    return pass;
}

// Convenience overload for callers that do not already have metadata.
std::vector<bool> compute_upstream_veto_per_track(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit,
    float dt_min_ns,
    float dt_max_ns)
{
    const auto metadata =
        build_track_veto_metadata(trkSegsInfo, trk_status, track_goodfit);

    return compute_upstream_veto_per_track(
        metadata,
        dt_min_ns,
        dt_max_ns);
}

// ============================================================================
// 4. Multi-track veto
// ============================================================================

// When enabled, veto a good target if another good downstream track
// with abs(PDG) == 11 satisfies:
//
//   |t_target - t_partner| <= dt_threshold_ns
//
// Important:
//   - abs(PDG) == 11 accepts either sign of the electron hypothesis.
//   - This function does not require the TARGET to be downstream or
//     electron-like; those restrictions may be applied elsewhere.
//   - Partners are drawn from the supplied metadata, not from a later
//     list of candidates surviving analysis cuts.
//   - Disabled vetoes, missing quality inputs, or insufficient PDG
//     entries produce an all-pass result.
std::vector<bool> compute_no_multi_trk_veto_per_track(
    const TrackVetoMetadataTable& metadata,
    const ROOT::VecOps::RVec<Int_t>& track_pdg,
    bool is_minus_sign_analysis,
    float dt_threshold_ns)
{
    const std::size_t trackCount = metadata.tracks.size();
    std::vector<bool> pass(trackCount, true);

    if (!is_minus_sign_analysis ||
        !metadata.has_complete_quality_inputs ||
        track_pdg.size() < trackCount) {
        return pass;
    }

    for (std::size_t target = 0; target < trackCount; ++target) {
        const auto& targetMetadata = metadata.tracks[target];

        const bool validTarget =
            targetMetadata.good &&
            targetMetadata.front.has_front &&
            std::isfinite(targetMetadata.front.time);

        if (!validTarget) {
            continue;
        }

        for (std::size_t partner = 0; partner < trackCount; ++partner) {
            if (partner == target) {
                continue;
            }

            const auto& partnerMetadata = metadata.tracks[partner];

            const bool validPartner =
                partnerMetadata.good &&
                partnerMetadata.front.has_front &&
                std::isfinite(partnerMetadata.front.time);

            const bool downstreamElectron =
                std::abs(track_pdg[partner]) == 11 &&
                partnerMetadata.direction == TrackDirection::Downstream;

            if (!validPartner || !downstreamElectron) {
                continue;
            }

            const float dt =
                targetMetadata.front.time - partnerMetadata.front.time;

            if (std::fabs(dt) <= dt_threshold_ns) {
                pass[target] = false;
                break;
            }
        }
    }

    return pass;
}

// Convenience overload for callers that do not already have metadata.
std::vector<bool> compute_no_multi_trk_veto_per_track(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& track_pdg,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit,
    bool is_minus_sign_analysis,
    float dt_threshold_ns)
{
    const auto metadata =
        build_track_veto_metadata(trkSegsInfo, trk_status, track_goodfit);

    return compute_no_multi_trk_veto_per_track(
        metadata,
        track_pdg,
        is_minus_sign_analysis,
        dt_threshold_ns);
}

// ============================================================================
// 5. Truth and reconstructed track-event construction
// ============================================================================

// Construct candidates through the shared builder, supplying a zero PID
// score for each input track.
//
// Despite the function name, this path still requires reconstructed
// segment, quality, and calorimeter inputs.
//
// Preserve the original behavior: this path always uses a TBB track loop.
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
    const ROOT::VecOps::RVec<Bool_t>& trk_tsdainter)
{
    gErrorIgnoreLevel = kError;

    std::vector<mu2e::TrackEvent> trackEvents;

    if (!compatibleOuterTrackSizes(
            trkmcsim, trksegsmc, trkSegsInfo, loopHelixInfo)) {
        std::cout << "event mismatch. event num = " << event_num
                  << " event subrun = " << event_subrun << std::endl;
        return trackEvents;
    }

    const auto metadata =
        build_track_veto_metadata(trkSegsInfo, trk_status, track_goodfit);

    // Signed upstream coincidence window: [40, 110] ns.
    const auto upstream_veto_pass =
        compute_upstream_veto_per_track(metadata, 40.0f, 110.0f);

    // Enable the multi-track veto with a 150 ns absolute-time window.
    const auto no_multi_trk_veto_pass =
        compute_no_multi_trk_veto_per_track(
            metadata, track_pdg, true, 150.0f);

    const ROOT::VecOps::RVec<Float_t> truthTrkPid(
        trkSegsInfo.size(), 0.0f);

    // Each worker accumulates candidates in its own vector.
    tbb::enumerable_thread_specific<std::vector<mu2e::TrackEvent>>
        threadLocal;

    tbb::parallel_for(
        tbb::blocked_range<std::size_t>(0, trkSegsInfo.size()),
        [&](const tbb::blocked_range<std::size_t>& range) {
            auto& localEvents = threadLocal.local();
            localEvents.reserve(localEvents.size() + range.size());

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
                        upstream_veto_pass,
                        no_multi_trk_veto_pass,
                        candidate)) {
                    continue;
                }

                localEvents.emplace_back(std::move(candidate));
            }
        });

    // Merge worker-local results after the parallel loop completes.
    // No original-input ordering is imposed by this merge.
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

// Construct candidates using the supplied reconstructed PID scores.
//
// Execution strategy:
//   - ROOT implicit MT enabled: process tracks serially within this call.
//   - ROOT implicit MT disabled: parallelize tracks with TBB.
//
// In both cases, the veto decisions are computed once before construction.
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
    const ROOT::VecOps::RVec<Float_t>& trkpid)
{
    gErrorIgnoreLevel = kError;

    std::vector<mu2e::TrackEvent> trackEvents;

    if (!compatibleOuterTrackSizes(
            trkmcsim, trksegsmc, trkSegsInfo, loopHelixInfo)) {
        std::cout << "size mismatch. event = " << event_num
                  << ", subrun = " << event_subrun << std::endl;
        return trackEvents;
    }

    const auto metadata =
        build_track_veto_metadata(trkSegsInfo, trk_status, track_goodfit);

    // Signed upstream coincidence window: [40, 110] ns.
    const auto upstream_veto_pass =
        compute_upstream_veto_per_track(metadata, 40.0f, 110.0f);

    // Preserve the existing unconditional enable flag.
    const auto no_multi_trk_veto_pass =
        compute_no_multi_trk_veto_per_track(
            metadata, track_pdg, true, 150.0f);

    tbb::enumerable_thread_specific<std::vector<mu2e::TrackEvent>>
        threadLocal;

    // Use the same candidate builder for serial and parallel execution.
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
                    upstream_veto_pass,
                    no_multi_trk_veto_pass,
                    candidate)) {
                return;
            }

            destination.emplace_back(std::move(candidate));
        };

    if (ROOT::IsImplicitMTEnabled()) {
        // Avoid adding a per-event parallel loop when ROOT IMT is enabled.
        auto& localEvents = threadLocal.local();
        localEvents.reserve(localEvents.size() + trkSegsInfo.size());

        for (std::size_t track = 0; track < trkSegsInfo.size(); ++track) {
            build_one_track(track, localEvents);
        }
    } else {
        tbb::parallel_for(
            tbb::blocked_range<std::size_t>(0, trkSegsInfo.size()),
            [&](const tbb::blocked_range<std::size_t>& range) {
                auto& localEvents = threadLocal.local();
                localEvents.reserve(localEvents.size() + range.size());

                for (std::size_t track = range.begin();
                     track < range.end();
                     ++track) {
                    build_one_track(track, localEvents);
                }
            });
    }

    // Move worker-local candidates into the returned collection.
    // The parallel path does not guarantee original-input ordering.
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

// ============================================================================
// 6. CRV coincidence selection
// ============================================================================

// Select the coincidence closest to the reference time offset:
//
//   t_track - t_CRV = 48.2
//
// Return a default-constructed coincidence if the input is empty.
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
            return std::fabs((trkfit_time - a.time) - 48.2f) <
                   std::fabs((trkfit_time - b.time) - 48.2f);
        });
}

// Select the coincidence with the smallest absolute track-time difference.
// Despite the function name, this does not sort or modify the input.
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

// Select using the same 48.2 reference offset as find_trigger_crvcoinc().
// Preserve this separate entry point for existing callers.
// This function does not sort or modify the input.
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
            return std::fabs((trkfit_time - a.time) - 48.2f) <
                   std::fabs((trkfit_time - b.time) - 48.2f);
        });
}

// Select the coincidence with the largest reconstructed Y position.
// This function does not sort or modify the input.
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

// ============================================================================
// 7. CRV photoelectron utilities
// ============================================================================

// Calculate the existing sector-dependent PE comparison value.
//
// For each readout side, nth_element places the second-smallest
// layer PE value at index 1. Index 0 then contains a smallest value.
// The remaining entries are not guaranteed to be sorted.
//
// This implementation assumes four layers and the expected side layout.
float findCRVPEThresholdCompare(
    const mu2e::CrvHitInfoReco& crvcoinc)
{
    float pes_side0[4] = {};
    float pes_side1[4] = {};

    for (int layer = 0; layer < 4; ++layer) {
        const int index = layer * mu2e::CRVId::nSidesPerBar;

        pes_side0[layer] = crvcoinc.sidePEsPerLayer[index];
        pes_side1[layer] = crvcoinc.sidePEsPerLayer[index + 1];
    }

    std::nth_element(pes_side0, pes_side0 + 1, pes_side0 + 4);
    std::nth_element(pes_side1, pes_side1 + 1, pes_side1 + 4);

    const int sector_type = crvcoinc.sectorType;

    if (sector_type == 1 ||
        sector_type == 2 ||
        sector_type == 9) {
        return std::max(pes_side0[1], pes_side1[1]);
    }

    if (sector_type == 3) {
        const float z = crvcoinc.pos.Z();

        if (z > -12351.1f && z < -9867.1f) {
            return std::max(pes_side0[0], pes_side1[0]);
        }

        return std::max(pes_side0[1], pes_side1[1]);
    }

    return std::max(pes_side0[0], pes_side1[0]);
}

// Print the PE arrays after the same partial ordering used above.
// These printed arrays are NOT in original detector-layer order.
void printPEsPerLayer(
    const mu2e::CrvHitInfoReco& crvcoinc)
{
    float pes_side0[4] = {};
    float pes_side1[4] = {};

    for (int layer = 0; layer < 4; ++layer) {
        const int index = layer * mu2e::CRVId::nSidesPerBar;

        pes_side0[layer] = crvcoinc.sidePEsPerLayer[index];
        pes_side1[layer] = crvcoinc.sidePEsPerLayer[index + 1];
    }

    std::nth_element(pes_side0, pes_side0 + 1, pes_side0 + 4);
    std::nth_element(pes_side1, pes_side1 + 1, pes_side1 + 4);

    std::cout << "PEsPerLayerSide0 = [ "
              << pes_side0[0] << ", "
              << pes_side0[1] << ", "
              << pes_side0[2] << ", "
              << pes_side0[3] << " ]" << std::endl;

    std::cout << "PEsPerLayerSide1 = [ "
              << pes_side1[0] << ", "
              << pes_side1[1] << ", "
              << pes_side1[2] << ", "
              << pes_side1[3] << " ]" << std::endl;
}

// ============================================================================
// 8. Track-to-CRV timing utilities
// ============================================================================

// Select the coincidence nearest the 48.2 reference offset, then store
// and return its SIGNED time difference.
//
// Preserve existing empty-input behavior: return the sentinel without
// updating the TrackEvent field.
float set_crv_min_dT_to_mid_dT_dist(
    mu2e::TrackEvent& trackEvent,
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time)
{
    if (crvcoincs.empty()) {
        return -9999.0f;
    }

    const auto minimum = std::min_element(
        crvcoincs.begin(),
        crvcoincs.end(),
        [trkfit_time](
            const mu2e::CrvHitInfoReco& a,
            const mu2e::CrvHitInfoReco& b) {
            return std::fabs((trkfit_time - a.time) - 48.2f) <
                   std::fabs((trkfit_time - b.time) - 48.2f);
        });

    const float delta_time = trkfit_time - minimum->time;
    trackEvent.set_min_dT(delta_time);

    return delta_time;
}

// Find the smallest strictly positive t_track - t_CRV.
//
// Only coincidences earlier than the track qualify.
// If none qualifies, store and return -9999.
float set_crv_min_dT(
    mu2e::TrackEvent& trackEvent,
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time)
{
    float best = std::numeric_limits<float>::infinity();

    for (const auto& coincidence : crvcoincs) {
        const float dt = trkfit_time - coincidence.time;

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

// Select the coincidence minimizing |t_track - t_CRV|.
//
// IMPORTANT: the stored and returned value is still SIGNED;
// "absolute" describes the selection criterion, not the output.
//
// Preserve existing empty-input behavior: return the sentinel without
// updating the TrackEvent field.
float set_crv_absolute_min_dT(
    mu2e::TrackEvent& trackEvent,
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time)
{
    if (crvcoincs.empty()) {
        return -9999.0f;
    }

    const auto minimum = std::min_element(
        crvcoincs.begin(),
        crvcoincs.end(),
        [trkfit_time](
            const mu2e::CrvHitInfoReco& a,
            const mu2e::CrvHitInfoReco& b) {
            return std::fabs(trkfit_time - a.time) <
                   std::fabs(trkfit_time - b.time);
        });

    const float delta_time = trkfit_time - minimum->time;
    trackEvent.set_absolute_min_dT(delta_time);

    return delta_time;
}

// Return side-0 and side-1 PE arrays in original layer order.
//
// Preserve the existing interface: a single-entry map whose key is the
// side-0 array and whose value is the side-1 array.
//
// The fixed arrays assume the expected four-layer detector layout.
std::map<std::array<float, 4>, std::array<float, 4>>
find_PEsPerLayer(mu2e::CrvHitInfoReco crvcoinc)
{
    std::map<std::array<float, 4>, std::array<float, 4>> pe_map;

    std::array<float, 4> side0 = {};
    std::array<float, 4> side1 = {};

    for (int side = 0; side < mu2e::CRVId::nSidesPerBar; ++side) {
        for (int layer = 0; layer < mu2e::CRVId::nLayers; ++layer) {
            const int index =
                layer * mu2e::CRVId::nSidesPerBar + side;

            const float pe = crvcoinc.sidePEsPerLayer[index];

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
