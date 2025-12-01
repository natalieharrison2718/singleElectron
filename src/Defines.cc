/*
  Defines.cc
  Author: Natalie Harrison
  Date: 2025-12-01

  Description:
    Utility functions used by the singleElectron analysis pipeline.

    This file contains:
      - makeTrackEvent(...) 
          Builds a vector<mu2e::TrackEvent> for an event from raw per-track and per-MC vectors.
          Inputs: per-track trkSegs, loop helix info, MC genealogy (trkmcsim), hit counts, calo info, etc.
          Behavior: currently designed to keep only electron-fit tracks (trk.pdg == 11) and expects
                    exactly one electron-fit per event for the intended analysis flow. It builds
                    TrackEvent objects using entrance segment info (sid==0) and MC matching.
      - printSimInfo(...)
          Debug helper to print MC genealogy for specific event ids (kept for diagnostics).
      - findTrackParent(...)
          Returns the SimInfo entry in a genealogy vector with the largest nhits (used as track parent).
      - findPrimaryParent(...)
          Returns the SimInfo with the largest momentum magnitude (primary cosmic parent).
      - tracks_pass_upstream(...)
          Filter helper: keeps only TrackEvent entries that pass upstream requirements.
      - tracks_pass_trkpid(...)
          Filter helper: applies trkpid matching based on requested_trkpid and trkpid_cut.

    Notes:
      - Functions accept large containers by const reference where appropriate to avoid unnecessary copying.
      - Defensive bounds checks added to prevent out-of-range indexing.
      - Debug helpers available; set 'debug' flags within functions if needed during diagnostics.

  Maintainership:
    If you modify function signatures used by EventWide or truthPDGEventWide_all,
    update callers accordingly.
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
    const ROOT::VecOps::RVec<Float_t>& calo_dt)
{
    const bool debug = false;
    gErrorIgnoreLevel = kError;

    std::vector<mu2e::TrackEvent> trackEvents;
    // Reserve based on expected number of track fits (may end up smaller)
    trackEvents.reserve(trkSegsInfo.size());

    // Basic consistency checks
    if (!(trkmcsim.size() == trkSegsInfo.size() &&
          trkmcsim.size() == loopHelixInfo.size() &&
          trkmcsim.size() == trksegsmc.size())) {
        if (debug) std::cerr << "Input vector sizes mismatch in makeTrackEvent()" << std::endl;
        return trackEvents;
    }

    // Require exactly one electron fit (PDG 11) for current analysis flow
    int num_eminus_track = 0;
    for (auto pdg : track_pdg) {
        if (pdg == 11) ++num_eminus_track;
    }
    if (num_eminus_track != 1) return trackEvents;

    for (size_t track = 0; track < trkSegsInfo.size(); ++track) {
        // Safety: check availability of per-track vectors before proceeding
        if (track >= track_pdg.size() ||
            track >= nhits.size() ||
            track >= track_fitcon.size() ||
            track >= track_nmatactive.size() ||
            track >= track_nnullambig.size() ||
            track >= calo_edep.size() ||
            track >= calo_dt.size() ||
            track >= trkqual.size() ||
            track >= trk_status.size()) {
            if (debug) std::cerr << "Index out of range for track " << track << "; skipping." << std::endl;
            continue;
        }

        int trk_pdg = track_pdg.at(track);
        if (trk_pdg != 11) continue; // only e- fits for now

        mu2e::TrackEvent trackEvent;
        bool is_upstream = false;

        // Work with copies of small per-track vectors for convenience
        const auto& trkSegInfoVec = trkSegsInfo.at(track);
        const auto& loopHelixVec = loopHelixInfo.at(track);
        const auto& trksegmc = trksegsmc.at(track);

        // Track-level placeholders
        float t0err = 999;
        float t0err1 = 999;
        float t0err2 = 999;
        float t1 = -999;

        // Inspect MC surface steps to set MC entrance/exit momenta
        for (const auto& step : trksegmc) {
            if (step.sid == 0) {
                trackEvent.set_mc_mom_entrance(step.mom.R());
            } else if (step.sid == 2) {
                trackEvent.set_mc_mom_exit(step.mom.R());
            }
        }

        // Loop over TrkSegInfo / LoopHelixInfo segments
        const size_t segCount = std::min(trkSegInfoVec.size(), loopHelixVec.size());
        for (size_t segIdx = 0; segIdx < segCount; ++segIdx) {
            const auto& trkSeg = trkSegInfoVec.at(segIdx);
            const auto& loopHelix = loopHelixVec.at(segIdx);

            if (trkSeg.sid >= 0 && trkSeg.sid < 3) {
                if (trkSeg.mom.Z() < 0) {
                    is_upstream = true;
                }

                if (trkSeg.sid == 0) {
                    t0err1 = loopHelix.t0err;
                } else if (trkSeg.sid == 1) {
                    t0err = loopHelix.t0err;
                    trackEvent.set_hit_count(nhits.at(track));
                    trackEvent.set_trk_mom_center(trkSeg.mom.R());
                    t1 = trkSeg.time;
                } else if (trkSeg.sid == 2) {
                    t0err2 = loopHelix.t0err;
                    trackEvent.set_trk_mom_exit(trkSeg.mom.R());
                }
            }
        }

        // Determine parent SimInfo objects
        mu2e::SimInfo parent = findPrimaryParent(trkmcsim.at(track));
        mu2e::SimInfo trackParent = findTrackParent(trkmcsim.at(track), false);
        int trkpid = trackParent.pdg;

        // Fill trackEvent using the "entrance" segment (sid==0) if present
        for (size_t segIdx = 0; segIdx < trkSegInfoVec.size(); ++segIdx) {
            const auto& trkSeg = trkSegInfoVec.at(segIdx);
            if (trkSeg.sid != 0) continue;

            const auto& loopHelix = loopHelixVec.at(segIdx);

            // upstream flag: 0 means not upstream, -1 means upstream (preserving existing behavior)
            trackEvent.set_upstream(is_upstream ? -1 : 0);

            // Basic per-track values
            trackEvent.set_calo_dt(calo_dt.at(track));
            trackEvent.set_calo_E(calo_edep.at(track));
            trackEvent.set_trk_status(trk_status.at(track));
            trackEvent.set_trkpid(trkpid);
            trackEvent.set_sector_number(sectorNumber);
            trackEvent.set_event_num(event_num);
            trackEvent.set_event_subrun(event_subrun);
            trackEvent.set_trkqual(trkqual.at(track));
            trackEvent.set_trk_nmatactive0(track_nmatactive.at(track));
            trackEvent.set_trk_fitcon(track_fitcon.at(track));

            // MC matching info
            trackEvent.set_sim_matched_hits(trackParent.nhits);
            trackEvent.set_sim_active_matched_hits(trackParent.nactive);
            trackEvent.set_sim_rank(trackParent.rank);
            trackEvent.set_sim_pdg_parent(parent.pdg);
            trackEvent.set_sim_pdg_parent_mom(parent.mom.R());
            trackEvent.set_sim_pdg_child(trackParent.pdg);
            trackEvent.set_sim_startCode(trackParent.startCode);
            trackEvent.set_sim_stopCode(trackParent.stopCode);
            trackEvent.set_sim_gen(trackParent.gen);

            // parent position
            trackEvent.set_sim_parent_x(parent.pos.X());
            trackEvent.set_sim_parent_y(parent.pos.Y());
            trackEvent.set_sim_parent_z(parent.pos.Z());

            // tracker and fit info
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

            // loop helix
            trackEvent.set_loophelix_maxr(loopHelix.maxr);
            trackEvent.set_loophelix_rad(loopHelix.rad);
            trackEvent.set_loophelix_lam(loopHelix.lam);
            trackEvent.set_loophelix_cx(loopHelix.cx);
            trackEvent.set_loophelix_cy(loopHelix.cy);
            trackEvent.set_loophelix_phi0(loopHelix.phi0);
            trackEvent.set_loophelix_t0(loopHelix.t0);
            trackEvent.set_loophelix_d0(loopHelix.d0);
            trackEvent.set_loophelix_tanDip(trkSeg.mom.Z() / TMath::Sqrt(trkSeg.mom.X() * trkSeg.mom.X() + trkSeg.mom.Y() * trkSeg.mom.Y()));

            // errors
            trackEvent.set_loophelix_raderr(loopHelix.raderr);
            trackEvent.set_loophelix_lamerr(loopHelix.lamerr);
            trackEvent.set_loophelix_cxerr(loopHelix.cxerr);
            trackEvent.set_loophelix_cyerr(loopHelix.cyerr);
            trackEvent.set_loophelix_phi0err(loopHelix.phi0err);
            trackEvent.set_loophelix_t0err(t0err);

            // push the filled trackEvent
            trackEvents.emplace_back(std::move(trackEvent));
            break; // only one entrance segment used per track (preserve original design)
        }
    }

    return trackEvents;
}

// Debug helper: print SimInfo genealogy for specific events
std::vector<mu2e::TrackEvent> printSimInfo(const std::vector<std::vector<mu2e::SimInfo>>& trkmcsim, int event_num, int event_subrun)
{
    const bool debug = true;
    std::vector<mu2e::TrackEvent> trackEvents;

    if (!debug) return trackEvents;

    // Example diagnostic printing for a few event IDs (original logic preserved)
    if ((event_num == 179399 && event_subrun == 9935) ||
        (event_num == 24297 && event_subrun == 55948) ||
        (event_num == 367451 && event_subrun == 4157)) {

        std::cout << "printSimInfo for event " << event_num << " subrun " << event_subrun << std::endl;
        for (size_t idx = 0; idx < trkmcsim.size(); ++idx) {
            const auto& genealogy = trkmcsim.at(idx);
            for (size_t pidx = 0; pidx < genealogy.size(); ++pidx) {
                const auto& g = genealogy.at(pidx);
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

mu2e::SimInfo findTrackParent(const std::vector<mu2e::SimInfo>& genealogy, bool debug)
{
    int index_of_max_nhits = -1;
    int max_nhits = -1;

    for (size_t i = 0; i < genealogy.size(); ++i) {
        if (debug) {
            std::cout << "mc index = " << i << " nhits = " << genealogy.at(i).nhits << " pdg = " << genealogy.at(i).pdg << std::endl;
        }
        if (genealogy.at(i).nhits > max_nhits) {
            max_nhits = genealogy.at(i).nhits;
            index_of_max_nhits = static_cast<int>(i);
        }
    }

    if (index_of_max_nhits >= 0) {
        return genealogy.at(index_of_max_nhits);
    } else {
        std::cerr << "WARNING: findTrackParent found no suitable parent; returning default SimInfo()" << std::endl;
        return mu2e::SimInfo();
    }
}

mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy)
{
    if (genealogy.empty()) {
        std::cerr << "WARNING: findPrimaryParent called with empty genealogy" << std::endl;
        return mu2e::SimInfo();
    }

    // Sort descending by momentum magnitude and return the largest
    std::sort(genealogy.begin(), genealogy.end(), [](const mu2e::SimInfo& a, const mu2e::SimInfo& b) {
        return a.mom.R() > b.mom.R();
    });

    return genealogy.at(0);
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

    // If trkpid_cut == 0 then require match with requested_trkpid, otherwise pass all
    if (static_cast<int>(trkpid_cut) == 0) {
        for (const auto& te : trackEvents) {
            if (te.get_trkpid() == requested_trkpid) result.push_back(te);
        }
    } else {
        // permissive case
        result = trackEvents;
    }

    return result;
}