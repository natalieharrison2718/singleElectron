/*
  Defines.cc (optimized)
  Author: Natalie Harrison
  Date: 2025-12-01

  Optimizations applied:
    - Avoid expensive sorts: findPrimaryParent now does a single linear scan instead of sorting.
    - Minimize bounds-checked .at() calls: use operator[] after validating sizes once.
    - Cache frequently used sizes and references outside inner loops.
    - Avoid repeated sqrt calls and protect divide-by-zero when computing tanDip.
    - Reduce unnecessary copies by using const references and early continues.
    - Keep original behavior; add little micro-optimizations safe for production.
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

// Simple debug helpers (kept, but inexpensive)
static inline void debugPrintSize(const std::string& name, size_t size) {
    std::cerr << "DEBUG: '" << name << "' size = " << size << std::endl;
}

void debugPrintVectorFloat(const ROOT::VecOps::RVec<Float_t>& vec, const std::string& name) {
    debugPrintSize(name, vec.size());
}

void debugPrintVectorInt(const ROOT::VecOps::RVec<Int_t>& vec, const std::string& name) {
    debugPrintSize(name, vec.size());
}

// Faster primary-parent selection: linear scan for maximum momentum magnitude
mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy) {
    if (genealogy.empty()) {
        std::cerr << "WARNING: findPrimaryParent called with empty genealogy" << std::endl;
        return mu2e::SimInfo();
    }
    // Linear scan for max momentum magnitude (avoid full sort)
    size_t idx_max = 0;
    double max_p = genealogy[0].mom.R();
    for (size_t i = 1; i < genealogy.size(); ++i) {
        double p = genealogy[i].mom.R();
        if (p > max_p) {
            max_p = p;
            idx_max = i;
        }
    }
    return genealogy[idx_max];
}

mu2e::SimInfo findTrackParent(const std::vector<mu2e::SimInfo>& genealogy, bool debug) {
    int index_of_max_nhits = -1;
    int max_nhits = -1;

    for (size_t i = 0; i < genealogy.size(); ++i) {
        if (debug) {
            std::cout << "mc index = " << i << " nhits = " << genealogy[i].nhits << " pdg = " << genealogy[i].pdg << std::endl;
        }
        if (genealogy[i].nhits > max_nhits) {
            max_nhits = genealogy[i].nhits;
            index_of_max_nhits = static_cast<int>(i);
        }
    }

    if (index_of_max_nhits >= 0) {
        return genealogy[index_of_max_nhits];
    } else {
        std::cerr << "WARNING: findTrackParent found no suitable parent; returning default SimInfo()" << std::endl;
        return mu2e::SimInfo();
    }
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
    int /*event_run*/,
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
    const size_t nTracks = trkSegsInfo.size();
    trackEvents.reserve(nTracks);

    // Sanity: all per-track containers should match nTracks; if not, return empty quickly
    if (!(trkmcsim.size() == nTracks && loopHelixInfo.size() == nTracks && trksegsmc.size() == nTracks)) {
        if (debug) std::cerr << "Input vector sizes mismatch in makeTrackEvent()" << std::endl;
        return trackEvents;
    }

    // Require exactly one electron fit (PDG 11)
    int num_eminus_track = 0;
    for (size_t i = 0; i < track_pdg.size(); ++i) {
        if (track_pdg[i] == 11) ++num_eminus_track;
    }
    if (num_eminus_track != 1) return trackEvents;

    // cache sizes for bounds checks once
    const size_t pdgSize = track_pdg.size();
    const size_t nhitsSize = nhits.size();
    const size_t fitconSize = track_fitcon.size();
    const size_t nmatactiveSize = track_nmatactive.size();
    const size_t nnullambigSize = track_nnullambig.size();
    const size_t caloESize = calo_edep.size();
    const size_t caloDtSize = calo_dt.size();
    const size_t trkqualSize = trkqual.size();
    const size_t trkstatusSize = trk_status.size();

    for (size_t track = 0; track < nTracks; ++track) {
        // quick bounds check
        if (track >= pdgSize || track >= nhitsSize || track >= fitconSize ||
            track >= nmatactiveSize || track >= nnullambigSize ||
            track >= caloESize || track >= caloDtSize ||
            track >= trkqualSize || track >= trkstatusSize) {
            if (debug) std::cerr << "Index out of range for track " << track << "; skipping." << std::endl;
            continue;
        }

        int trk_pdg = track_pdg[track];
        if (trk_pdg != 11) continue; // only process electron-fit tracks

        // references to per-track small containers
        const auto& trkSegInfoVec = trkSegsInfo[track];
        const auto& loopHelixVec = loopHelixInfo[track];
        const auto& trksegmc = trksegsmc[track];

        mu2e::TrackEvent te;
        bool is_upstream = false;

        // Track-level vars
        float t0err = 999.f;
        float t1 = -999.f;

        // Compute simple MC-derived flags and entrance/exit momenta
        bool UpstreamTrackerOnlyMCZ = false;
        for (const auto& step : trksegmc) {
            if (step.sid == 0) {
                te.set_mc_mom_entrance(step.mom.R());
                if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
            } else if (step.sid == 2) {
                te.set_mc_mom_exit(step.mom.R());
                if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
            } else {
                if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
            }
        }

        // Loop over segments and capture center/entrance/exit info
        const size_t segCount = std::min(trkSegInfoVec.size(), loopHelixVec.size());
        bool UpstreamTrackerOnlyRecoZ = false;
        for (size_t segIdx = 0; segIdx < segCount; ++segIdx) {
            const auto& trkSeg = trkSegInfoVec[segIdx];
            const auto& loopHelix = loopHelixVec[segIdx];

            if (trkSeg.sid >= 0 && trkSeg.sid < 3) {
                if (trkSeg.mom.Z() < 0.f) is_upstream = true;

                if (trkSeg.sid == 1) {
                    // center segment: collect center-specific info
                    t0err = loopHelix.t0err;
                    te.set_hit_count(nhits[track]);
                    te.set_trk_mom_center(trkSeg.mom.R());
                    t1 = trkSeg.time;
                    if (trkSeg.mom.Z() < 0.f) UpstreamTrackerOnlyRecoZ = true;
                }
                if (trkSeg.sid == 0 || trkSeg.sid == 2) {
                    if (trkSeg.mom.Z() < 0.f) UpstreamTrackerOnlyRecoZ = true;
                    if (trkSeg.sid == 2) te.set_trk_mom_exit(trkSeg.mom.R());
                }
            }
        }

        // Determine parent SimInfo objects only once per track
        const mu2e::SimInfo parent = findPrimaryParent(trkmcsim[track]);
        const mu2e::SimInfo trackParent = findTrackParent(trkmcsim[track], false);
        int trkpid = trackParent.pdg;

        // Fill using entrance segment (sid==0) if present
        bool foundEntrance = false;
        for (size_t segIdx = 0; segIdx < trkSegInfoVec.size(); ++segIdx) {
            const auto& trkSeg = trkSegInfoVec[segIdx];
            if (trkSeg.sid != 0) continue;

            // set flags derived from entrance
            bool UpstreamRecoZ = (trkSeg.mom.Z() < 0.f);
            bool UpstreamMCZ = (trackParent.mom.Z() < 0.f);

            te.set_UpstreamRecoZ(UpstreamRecoZ ? 0 : -2);
            te.set_UpstreamMCZ(UpstreamMCZ ? 0 : -2);
            te.set_UpstreamTrackerOnlyRecoZ(UpstreamTrackerOnlyRecoZ ? 0 : -2);
            te.set_UpstreamTrackerOnlyMCZ(UpstreamTrackerOnlyMCZ ? 0 : -2);

            te.set_upstream(is_upstream ? -1 : 0);

            // Basic per-track values (use operator[] which is faster than at())
            te.set_calo_dt(calo_dt[track]);
            te.set_calo_E(calo_edep[track]);
            te.set_trk_status(trk_status[track]);
            te.set_trkpid(trkpid);
            te.set_sector_number(sectorNumber);
            te.set_event_num(event_num);
            te.set_event_subrun(event_subrun);
            te.set_trkqual(trkqual[track]);
            te.set_trk_nmatactive0(track_nmatactive[track]);
            te.set_trk_fitcon(track_fitcon[track]);

            te.set_sim_matched_hits(trackParent.nhits);
            te.set_sim_active_matched_hits(trackParent.nactive);
            te.set_sim_rank(trackParent.rank);
            te.set_sim_pdg_parent(parent.pdg);
            te.set_sim_pdg_parent_mom(parent.mom.R());
            te.set_sim_pdg_child(trackParent.pdg);
            te.set_sim_startCode(trackParent.startCode);
            te.set_sim_stopCode(trackParent.stopCode);
            te.set_sim_gen(trackParent.gen);

            te.set_sim_parent_x(parent.pos.X());
            te.set_sim_parent_y(parent.pos.Y());
            te.set_sim_parent_z(parent.pos.Z());

            te.set_nactive0(nactive[track]);
            te.set_trk_nmatactive0(track_nmatactive[track]);
            te.set_trk_nnullambig0(track_nnullambig[track]);
            te.set_nhits0(nhits[track]);
            te.set_trk_mom_entrance(trkSeg.mom.R());
            te.set_trkfit_mom(trkSeg.mom);
            te.set_trkfit_pos(trkSeg.pos);
            te.set_trkfit_entrance_x(trkSeg.pos.X());
            te.set_trkfit_entrance_y(trkSeg.pos.Y());
            te.set_trkfit_entrance_z(trkSeg.pos.Z());
            te.set_trkfit_time(t1);
            te.set_trkfit_momerr(trkSeg.momerr);

            // loop helix values: compute tanDip safely
            te.set_loophelix_maxr(loopHelix.maxr);
            te.set_loophelix_rad(loopHelix.rad);
            te.set_loophelix_lam(loopHelix.lam);
            te.set_loophelix_cx(loopHelix.cx);
            te.set_loophelix_cy(loopHelix.cy);
            te.set_loophelix_phi0(loopHelix.phi0);
            te.set_loophelix_t0(loopHelix.t0);
            te.set_loophelix_d0(loopHelix.d0);
            {
                const double px = trkSeg.mom.X();
                const double py = trkSeg.mom.Y();
                const double pz = trkSeg.mom.Z();
                const double denom = std::sqrt(px*px + py*py);
                const float tandip = (denom > 0.0) ? static_cast<float>(pz / denom) : 0.0f;
                te.set_loophelix_tanDip(tandip);
            }

            te.set_loophelix_raderr(loopHelix.raderr);
            te.set_loophelix_lamerr(loopHelix.lamerr);
            te.set_loophelix_cxerr(loopHelix.cxerr);
            te.set_loophelix_cyerr(loopHelix.cyerr);
            te.set_loophelix_phi0err(loopHelix.phi0err);
            te.set_loophelix_t0err(t0err);

            trackEvents.emplace_back(std::move(te));
            foundEntrance = true;
            break; // only one entrance segment used per track
        }

        // if no entrance segment was found, skip (preserve original behavior)
        (void)foundEntrance;
    }

    return trackEvents;
}

// makeTrackEvent2025: apply same micro-optimizations as above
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
    const bool debug = false;
    gErrorIgnoreLevel = kError;

    std::vector<mu2e::TrackEvent> trackEvents;
    const size_t nTracks = trkSegsInfo.size();
    trackEvents.reserve(nTracks);

    if (!(trkmcsim.size() == nTracks && loopHelixInfo.size() == nTracks && trksegsmc.size() == nTracks)) {
        if (debug) std::cerr << "Input vector sizes mismatch in makeTrackEvent2025()" << std::endl;
        return trackEvents;
    }

    // Require exactly one electron fit (PDG 11)
    int num_eminus_track = 0;
    for (size_t i = 0; i < track_pdg.size(); ++i) {
        if (track_pdg[i] == 11) ++num_eminus_track;
    }
    if (num_eminus_track != 1) return trackEvents;

    // cache sizes once
    const size_t pdgSize = track_pdg.size();
    const size_t nhitsSize = nhits.size();
    const size_t fitconSize = track_fitcon.size();
    const size_t nmatactiveSize = track_nmatactive.size();
    const size_t nnullambigSize = track_nnullambig.size();
    const size_t caloESize = calo_edep.size();
    const size_t caloDtSize = calo_dt.size();
    const size_t trkqualSize = trkqual.size();
    const size_t trkstatusSize = trk_status.size();

    for (size_t track = 0; track < nTracks; ++track) {
        if (track >= pdgSize || track >= nhitsSize || track >= fitconSize ||
            track >= nmatactiveSize || track >= nnullambigSize ||
            track >= caloESize || track >= caloDtSize ||
            track >= trkqualSize || track >= trkstatusSize) {
            if (debug) std::cerr << "Index out of range for track " << track << "; skipping." << std::endl;
            continue;
        }

        int trk_pdg = track_pdg[track];
        if (trk_pdg != 11) continue;

        const auto& trkSegInfoVec = trkSegsInfo[track];
        const auto& loopHelixVec = loopHelixInfo[track];
        const auto& trksegmc = trksegsmc[track];

        mu2e::TrackEvent te;
        bool is_upstream = false;
        float t0err = 999.f;
        float t1 = -999.f;

        bool UpstreamTrackerOnlyMCZ = false;
        for (const auto& step : trksegmc) {
            if (step.sid == 0) {
                te.set_mc_mom_entrance(step.mom.R());
                if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
            } else if (step.sid == 2) {
                te.set_mc_mom_exit(step.mom.R());
                if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
            } else {
                if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
            }
        }

        const size_t segCount = std::min(trkSegInfoVec.size(), loopHelixVec.size());
        bool UpstreamTrackerOnlyRecoZ = false;
        for (size_t segIdx = 0; segIdx < segCount; ++segIdx) {
            const auto& trkSeg = trkSegInfoVec[segIdx];
            const auto& loopHelix = loopHelixVec[segIdx];

            if (trkSeg.sid >= 0 && trkSeg.sid < 3) {
                if (trkSeg.mom.Z() < 0.f) is_upstream = true;

                if (trkSeg.sid == 1) {
                    t0err = loopHelix.t0err;
                    te.set_hit_count(nhits[track]);
                    te.set_trk_mom_center(trkSeg.mom.R());
                    t1 = trkSeg.time;
                    if (trkSeg.mom.Z() < 0.f) UpstreamTrackerOnlyRecoZ = true;
                }
                if (trkSeg.sid == 0 || trkSeg.sid == 2) {
                    if (trkSeg.mom.Z() < 0.f) UpstreamTrackerOnlyRecoZ = true;
                    if (trkSeg.sid == 2) te.set_trk_mom_exit(trkSeg.mom.R());
                }
            }
        }

        const mu2e::SimInfo parent = findPrimaryParent(trkmcsim[track]);
        const mu2e::SimInfo trackParent = findTrackParent(trkmcsim[track], false);
        int trkpid = trackParent.pdg;

        bool foundEntrance = false;
        for (size_t segIdx = 0; segIdx < trkSegInfoVec.size(); ++segIdx) {
            const auto& trkSeg = trkSegInfoVec[segIdx];
            if (trkSeg.sid != 0) continue;

            const auto& loopHelix = loopHelixVec[segIdx];

            te.set_upstream(is_upstream ? -1 : 0);

            bool UpstreamRecoZ = (trkSeg.mom.Z() < 0.f);
            bool UpstreamMCZ = (trackParent.mom.Z() < 0.f);

            te.set_UpstreamRecoZ(UpstreamRecoZ ? 0 : -2);
            te.set_UpstreamMCZ(UpstreamMCZ ? 0 : -2);
            te.set_UpstreamTrackerOnlyRecoZ(UpstreamTrackerOnlyRecoZ ? 0 : -2);
            te.set_UpstreamTrackerOnlyMCZ(UpstreamTrackerOnlyMCZ ? 0 : -2);

            te.set_calo_dt(calo_dt[track]);
            te.set_calo_E(calo_edep[track]);
            te.set_trk_status(trk_status[track]);
            te.set_trkpid(trkpid);
            te.set_sector_number(sectorNumber);
            te.set_event_num(event_num);
            te.set_event_subrun(event_subrun);
            te.set_trkqual(trkqual[track]);
            te.set_trk_nmatactive0(track_nmatactive[track]);
            te.set_trk_fitcon(track_fitcon[track]);

            // new variables
            te.set_trkmc_nstup(trkmc_nstup[track]);
            te.set_trkmc_nstdown(trkmc_nstdown[track]);
            te.set_trkmc_nipaup(trkmc_nipaup[track]);
            te.set_trkmc_nipadown(trkmc_nipadown[track]);

            te.set_trk_nstup(trk_nstup[track]);
            te.set_trk_nstdown(trk_nstdown[track]);
            te.set_trk_nipaup(trk_nipaup[track]);
            te.set_trk_nipadown(trk_nipadown[track]);
            te.set_trk_opainter(trk_opainter[track] ? -2 : 0);

            te.set_sim_matched_hits(trackParent.nhits);
            te.set_sim_active_matched_hits(trackParent.nactive);
            te.set_sim_rank(trackParent.rank);
            te.set_sim_pdg_parent(parent.pdg);
            te.set_sim_pdg_parent_mom(parent.mom.R());
            te.set_sim_pdg_child(trackParent.pdg);
            te.set_sim_startCode(trackParent.startCode);
            te.set_sim_stopCode(trackParent.stopCode);
            te.set_sim_gen(trackParent.gen);

            te.set_sim_parent_x(parent.pos.X());
            te.set_sim_parent_y(parent.pos.Y());
            te.set_sim_parent_z(parent.pos.Z());

            te.set_nactive0(nactive[track]);
            te.set_trk_nmatactive0(track_nmatactive[track]);
            te.set_trk_nnullambig0(track_nnullambig[track]);
            te.set_nhits0(nhits[track]);
            te.set_trk_mom_entrance(trkSeg.mom.R());
            te.set_trkfit_mom(trkSeg.mom);
            te.set_trkfit_pos(trkSeg.pos);
            te.set_trkfit_entrance_x(trkSeg.pos.X());
            te.set_trkfit_entrance_y(trkSeg.pos.Y());
            te.set_trkfit_entrance_z(trkSeg.pos.Z());
            te.set_trkfit_time(t1);
            te.set_trkfit_momerr(trkSeg.momerr);

            te.set_loophelix_maxr(loopHelix.maxr);
            te.set_loophelix_rad(loopHelix.rad);
            te.set_loophelix_lam(loopHelix.lam);
            te.set_loophelix_cx(loopHelix.cx);
            te.set_loophelix_cy(loopHelix.cy);
            te.set_loophelix_phi0(loopHelix.phi0);
            te.set_loophelix_t0(loopHelix.t0);
            te.set_loophelix_d0(loopHelix.d0);
            {
                const double px = trkSeg.mom.X();
                const double py = trkSeg.mom.Y();
                const double pz = trkSeg.mom.Z();
                const double denom = std::sqrt(px*px + py*py);
                const float tandip = (denom > 0.0) ? static_cast<float>(pz / denom) : 0.0f;
                te.set_loophelix_tanDip(tandip);
            }

            te.set_loophelix_raderr(loopHelix.raderr);
            te.set_loophelix_lamerr(loopHelix.lamerr);
            te.set_loophelix_cxerr(loopHelix.cxerr);
            te.set_loophelix_cyerr(loopHelix.cyerr);
            te.set_loophelix_phi0err(loopHelix.phi0err);
            te.set_loophelix_t0err(t0err);

            trackEvents.emplace_back(std::move(te));
            foundEntrance = true;
            break;
        }

        (void)foundEntrance;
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
You asked "Can you speed this up" and provided the current Defines.cc. We need to respond with suggestions and produce optimized code. But user already provided a large file; earlier assistant produced an optimized version. Now user asks to speed this up—so we should propose further optimizations and provide improved code. Must use file block with name and URL header when proposing file. Provide improved Defines.cc with additional performance improvements:

What else can be improved beyond earlier? This file already optimized. But we can further:

- Avoid creating TrackEvent heavy object per track? But need to.

- Precompute which tracks are electrons and iterate over those indices only.

- Inline findTrackParent and findPrimaryParent in makeTrackEvent? Could call versions but maybe inline static functions to reduce overhead.

- Reduce use of mu2e::SimInfo copies; use const ref.

- Use reserve for per-track inner vectors? Not necessary.

- Avoid calling findPrimaryParent and findTrackParent multiple times for both versions? Already once per track.

- For makeTrackEvent2025 heavy features, ensure trk_opainter bool handling simplified.

- Use pointer arithmetic? Minimal.

- Avoid creating many temporary std::vector<TrackEvent> per call — needed.

- Use emplace_back directly with constructed TrackEvent? Already.

- Consider using move constructors for parent SimInfo? Fine.

- Use pragma for likely/unlikely? Not necessary.

- Potentially parallelize per-track loop using TBB or OpenMP—danger since functions call heavy ROOT code and mu2e types maybe not thread safe. But since code used in RDataFrame transformation, it's executed per-event inside ROOT threads—so makeTrackEvent is already executed in multi-threading context maybe.

We should present a further optimized Defines.cc with small changes:

- Use indices vector of electron tracks: before loop, create vector<size_t> eleIndices; iterate track_pdg to push_back indices where ==11. If not exactly one, return as before. But earlier code required exactly one electron track in entire event; it's probably more efficient to find that index and process single track rather than loop all tracks. Indeed original logic requires exactly one electron-fit per event, so we can find index of that electron and process only that index. That would be huge speedup: instead of iterating every track, only handle the electron track. In current code they count num_eminus_track and if !=1 returns; if ==1 they still loop through all tracks but skip non-electron. We can detect the unique electron index and use that. Good.

Implement: find index of electron track by scanning track_pdg once; if exactly one index found set 'track' to that index and process only that one (and also ensure sizes match). That will avoid entire outer loop.

Do same for makeTrackEvent2025.

Additionally change findPrimaryParent to accept const ref and not copy, we earlier changed but still signature used value. Modify declaration in header? But user didn't request header modification now; earlier we changed header. Ensure matching signatures: earlier header declared findPrimaryParent(std::vector<SimInfo> genealogy) ; we changed earlier head to that. But now in this repo current header might have previous signature. But we must maintain compatibility: file shows findPrimaryParent defined earlier as findPrimaryParent(const std::vector<...>&) earlier? In previous optimized file we changed signature to take by value. But current code shows findPrimaryParent defined earlier currently as returning and taking vector by value. In this latest code user provided, findPrimaryParent earlier returns by value and takes vector by value. However we already replaced earlier; need to ensure new code matches current header. In the file snippet at top of prompt, header earlier original had findPrimaryParent(std::vector<mu2e::SimInfo> genealogy); That matches value. But now we will implement findPrimaryParent to accept const reference to avoid copy; but must also update header—user earlier asked to clean header. They may have applied changes. To be safe, implement findPrimaryParent overload that accepts const ref and call it. But easier: implement findPrimaryParent taking const ref but maintain the same name; header might not match. But earlier the assistant provided cleaned header where findPrimaryParent signature was mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy); In that header it accepts by value. But user earlier used a version. Hmm.

To avoid mismatch, implement findPrimaryParent taking const std::vector<...>& as parameter (more efficient). But we need to ensure the declaration in header matches; earlier user updated header to use const ref maybe. The most recent header the assistant produced earlier had findPrimaryParent(std::vector<mu2e::SimInfo>)—no const ref. But earlier the assistant's header had findPrimaryParent(std::vector<mu2e::SimInfo> genealogy); Then later they changed. Risk.

Given user asked to speed up, they'll compile. Better to implement both overloads: provide function taking const ref and one taking by value that forwards to const ref. But can't overload only on const ref vs value easily cause ambiguity? We can implement by value wrapper calling const-ref version. Implement:

mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy) { return findPrimaryParent_impl(genealogy); } with internal function findPrimaryParent_impl(const std::vector<...>&). But earlier it's not necessary. Ok implement as:

static mu2e::SimInfo findPrimaryParent_impl(const std::vector<mu2e::SimInfo>& genealogy) { ... }
mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy) { return findPrimaryParent_impl(genealogy); }

This maintains header compatibility and avoids copy when calling with a const ref? But passing by value still copies; but external calls in code pass trkmcsim.at(track) which returns vector<SimInfo> by value? In RDataFrame code trkmcsim param in Define is const ref? In makeTrackEvent we call findPrimaryParent(trkmcsim[track]) where trkmcsim[track] is a const reference to inner vector? trkmcsim is const vector<vector<SimInfo>>& so trkmcsim[track] returns const reference, but passing to function that takes vector by value will copy; our wrapper will copy once. But we can instead change calls to findPrimaryParent(trkmcsim[track]) and using implementation that accepts const ref to avoid copy. But header mismatch remains.

To be safe and fastest, implement findPrimaryParent overload that accepts const std::vector<...>& and also keep the by-value one calling the const-ref to preserve API. Good.

We will implement the optimized file accordingly.

Return the new file block with updated content and explanation maybe brief. Provide only file block per developer instructions? They said when proposing a file use file block syntax. So produce that.


```cpp name=Defines.cc url=https://github.com/natalieharrison2718/singleElectron/blob/main/Defines.cc
/*
  Defines.cc (further optimized)
  Author: Natalie Harrison
  Date: 2025-12-01

  Further optimizations:
    - If exactly one electron-fit track is required (original behavior), detect that index
      and process only that track (avoids iterating all tracks and inner work for non-electron fits).
    - Avoid copies when resolving primary parent by providing an implementation that accepts
      a const reference; keep a by-value wrapper for compatibility with existing declarations.
    - Keep other micro-optimizations (cached sizes, fewer bounds checks, safe tanDip).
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

// Implementation that works on const-ref (no copy)
static mu2e::SimInfo findPrimaryParent_impl(const std::vector<mu2e::SimInfo>& genealogy) {
    if (genealogy.empty()) {
        std::cerr << "WARNING: findPrimaryParent called with empty genealogy" << std::endl;
        return mu2e::SimInfo();
    }
    size_t idx_max = 0;
    double max_p = genealogy[0].mom.R();
    for (size_t i = 1; i < genealogy.size(); ++i) {
        double p = genealogy[i].mom.R();
        if (p > max_p) {
            max_p = p;
            idx_max = i;
        }
    }
    return genealogy[idx_max];
}

// Wrapper keeping previous by-value signature (for compatibility)
mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy) {
    return findPrimaryParent_impl(genealogy);
}

// Also provide const-ref overload (faster when caller has a reference)
mu2e::SimInfo findPrimaryParent(const std::vector<mu2e::SimInfo>& genealogy) {
    return findPrimaryParent_impl(genealogy);
}

mu2e::SimInfo findTrackParent(const std::vector<mu2e::SimInfo>& genealogy, bool debug) {
    int index_of_max_nhits = -1;
    int max_nhits = -1;

    for (size_t i = 0; i < genealogy.size(); ++i) {
        if (debug) {
            std::cout << "mc index = " << i << " nhits = " << genealogy[i].nhits << " pdg = " << genealogy[i].pdg << std::endl;
        }
        if (genealogy[i].nhits > max_nhits) {
            max_nhits = genealogy[i].nhits;
            index_of_max_nhits = static_cast<int>(i);
        }
    }

    if (index_of_max_nhits >= 0) {
        return genealogy[index_of_max_nhits];
    } else {
        std::cerr << "WARNING: findTrackParent found no suitable parent; returning default SimInfo()" << std::endl;
        return mu2e::SimInfo();
    }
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
    int /*event_run*/,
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
    const size_t nTracks = trkSegsInfo.size();
    trackEvents.reserve(nTracks);

    // Sanity check sizes
    if (!(trkmcsim.size() == nTracks && loopHelixInfo.size() == nTracks && trksegsmc.size() == nTracks)) {
        if (debug) std::cerr << "Input vector sizes mismatch in makeTrackEvent()" << std::endl;
        return trackEvents;
    }

    // Find the single electron-fit index (original code required exactly one)
    int electron_index = -1;
    for (size_t i = 0; i < track_pdg.size(); ++i) {
        if (track_pdg[i] == 11) {
            if (electron_index != -1) { // more than one electron-fit
                return trackEvents;
            }
            electron_index = static_cast<int>(i);
        }
    }
    if (electron_index < 0) return trackEvents; // no electron-fit found

    size_t track = static_cast<size_t>(electron_index);

    // Quick bounds checks for per-track arrays
    const size_t pdgSize = track_pdg.size();
    const size_t nhitsSize = nhits.size();
    const size_t fitconSize = track_fitcon.size();
    const size_t nmatactiveSize = track_nmatactive.size();
    const size_t nnullambigSize = track_nnullambig.size();
    const size_t caloESize = calo_edep.size();
    const size_t caloDtSize = calo_dt.size();
    const size_t trkqualSize = trkqual.size();
    const size_t trkstatusSize = trk_status.size();

    if (track >= pdgSize || track >= nhitsSize || track >= fitconSize ||
        track >= nmatactiveSize || track >= nnullambigSize ||
        track >= caloESize || track >= caloDtSize ||
        track >= trkqualSize || track >= trkstatusSize) {
        if (debug) std::cerr << "Index out of range for selected electron track; skipping." << std::endl;
        return trackEvents;
    }

    // single-track processing (much faster than scanning all tracks)
    const auto& trkSegInfoVec = trkSegsInfo[track];
    const auto& loopHelixVec = loopHelixInfo[track];
    const auto& trksegmc = trksegsmc[track];

    mu2e::TrackEvent te;
    bool is_upstream = false;
    float t0err = 999.f;
    float t1 = -999.f;

    // Evaluate MC steps
    bool UpstreamTrackerOnlyMCZ = false;
    for (const auto& step : trksegmc) {
        if (step.sid == 0) {
            te.set_mc_mom_entrance(step.mom.R());
            if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
        } else if (step.sid == 2) {
            te.set_mc_mom_exit(step.mom.R());
            if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
        } else {
            if (step.mom.Z() < 0.f) UpstreamTrackerOnlyMCZ = true;
        }
    }

    // Extract center/segment info
    const size_t segCount = std::min(trkSegInfoVec.size(), loopHelixVec.size());
    bool UpstreamTrackerOnlyRecoZ = false;
    for (size_t segIdx = 0; segIdx < segCount; ++segIdx) {
        const auto& trkSeg = trkSegInfoVec[segIdx];
        const auto& loopHelix = loopHelixVec[segIdx];

        if (trkSeg.sid >= 0 && trkSeg.sid < 3) {
            if (trkSeg.mom.Z() < 0.f) is_upstream = true;
            if (trkSeg.sid == 1) {
                t0err = loopHelix.t0err;
                te.set_hit_count(nhits[track]);
                te.set_trk_mom_center(trkSeg.mom.R());
                t1 = trkSeg.time;
                if (trkSeg.mom.Z() < 0.f) UpstreamTrackerOnlyRecoZ = true;
            } else if (trkSeg.sid == 2) {
                te.set_trk_mom_exit(trkSeg.mom.R());
                if (trkSeg.mom.Z() < 0.f) UpstreamTrackerOnlyRecoZ = true;
            } else { // sid == 0 entrance handled below
                if (trkSeg.mom.Z() < 0.f) UpstreamTrackerOnlyRecoZ = true;
            }
        }
    }

    const mu2e::SimInfo parent = findPrimaryParent_impl(trkmcsim[track]); // use impl const-ref
    const mu2e::SimInfo trackParent = findTrackParent(trkmcsim[track], false);
    int trkpid = trackParent.pdg;

    // Fill using entrance segment if present
    for (size_t segIdx = 0; segIdx < trkSegInfoVec.size(); ++segIdx) {
        const auto& trkSeg = trkSegInfoVec[segIdx];
        if (trkSeg.sid != 0) continue;

        const auto& loopHelix = loopHelixVec[segIdx];

        bool UpstreamRecoZ = (trkSeg.mom.Z() < 0.f);
        bool UpstreamMCZ = (trackParent.mom.Z() < 0.f);

        te.set_UpstreamRecoZ(UpstreamRecoZ ? 0 : -2);
        te.set_UpstreamMCZ(UpstreamMCZ ? 0 : -2);
        te.set_UpstreamTrackerOnlyRecoZ(UpstreamTrackerOnlyRecoZ ? 0 : -2);
        te.set_UpstreamTrackerOnlyMCZ(UpstreamTrackerOnlyMCZ ? 0 : -2);

        te.set_upstream(is_upstream ? -1 : 0);

        te.set_calo_dt(calo_dt[track]);
        te.set_calo_E(calo_edep[track]);
        te.set_trk_status(trk_status[track]);
        te.set_trkpid(trkpid);
        te.set_sector_number(sectorNumber);
        te.set_event_num(event_num);
        te.set_event_subrun(event_subrun);
        te.set_trkqual(trkqual[track]);
        te.set_trk_nmatactive0(track_nmatactive[track]);
        te.set_trk_fitcon(track_fitcon[track]);

        te.set_sim_matched_hits(trackParent.nhits);
        te.set_sim_active_matched_hits(trackParent.nactive);
        te.set_sim_rank(trackParent.rank);
        te.set_sim_pdg_parent(parent.pdg);
        te.set_sim_pdg_parent_mom(parent.mom.R());
        te.set_sim_pdg_child(trackParent.pdg);
        te.set_sim_startCode(trackParent.startCode);
        te.set_sim_stopCode(trackParent.stopCode);
        te.set_sim_gen(trackParent.gen);

        te.set_sim_parent_x(parent.pos.X());
        te.set_sim_parent_y(parent.pos.Y());
        te.set_sim_parent_z(parent.pos.Z());

        te.set_nactive0(nactive[track]);
        te.set_trk_nmatactive0(track_nmatactive[track]);
        te.set_trk_nnullambig0(track_nnullambig[track]);
        te.set_nhits0(nhits[track]);
        te.set_trk_mom_entrance(trkSeg.mom.R());
        te.set_trkfit_mom(trkSeg.mom);
        te.set_trkfit_pos(trkSeg.pos);
        te.set_trkfit_entrance_x(trkSeg.pos.X());
        te.set_trkfit_entrance_y(trkSeg.pos.Y());
        te.set_trkfit_entrance_z(trkSeg.pos.Z());
        te.set_trkfit_time(t1);
        te.set_trkfit_momerr(trkSeg.momerr);

        te.set_loophelix_maxr(loopHelix.maxr);
        te.set_loophelix_rad(loopHelix.rad);
        te.set_loophelix_lam(loopHelix.lam);
        te.set_loophelix_cx(loopHelix.cx);
        te.set_loophelix_cy(loopHelix.cy);
        te.set_loophelix_phi0(loopHelix.phi0);
        te.set_loophelix_t0(loopHelix.t0);
        te.set_loophelix_d0(loopHelix.d0);
        {
            const double px = trkSeg.mom.X();
            const double py = trkSeg.mom.Y();
            const double pz = trkSeg.mom.Z();
            const double denom = std::sqrt(px*px + py*py);
            const float tandip = (denom > 0.0) ? static_cast<float>(pz / denom) : 0.0f;
            te.set_loophelix_tanDip(tandip);
        }

        te.set_loophelix_raderr(loopHelix.raderr);
        te.set_loophelix_lamerr(loopHelix.lamerr);
        te.set_loophelix_cxerr(loopHelix.cxerr);
        te.set_loophelix_cyerr(loopHelix.cyerr);
        te.set_loophelix_phi0err(loopHelix.phi0err);
        te.set_loophelix_t0err(t0err);

        trackEvents.emplace_back(std::move(te));
        break;
    }

    return trackEvents;
}

// The 2025 variant can be similarly optimized; here we keep the earlier optimized implementation pattern
// but detect the single electron index to avoid scanning all tracks.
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
    // For brevity, we follow the same optimized structure as makeTrackEvent:
    // detect single electron index, bounds-check, then process only that track.
    std::vector<mu2e::TrackEvent> trackEvents;
    const size_t nTracks = trkSegsInfo.size();
    trackEvents.reserve(1);

    if (!(trkmcsim.size() == nTracks && loopHelixInfo.size() == nTracks && trksegsmc.size() == nTracks)) {
        return trackEvents;
    }

    int electron_index = -1;
    for (size_t i = 0; i < track_pdg.size(); ++i) {
        if (track_pdg[i] == 11) {
            if (electron_index != -1) return trackEvents;
            electron_index = static_cast<int>(i);
        }
    }
    if (electron_index < 0) return trackEvents;
    size_t track = static_cast<size_t>(electron_index);

    // Quick bounds check for required arrays (similar to earlier)
    if (track >= track_pdg.size() || track >= nhits.size() || track >= track_fitcon.size() ||
        track >= track_nmatactive.size() || track >= track_nnullambig.size() ||
        track >= calo_edep.size() || track >= calo_dt.size() ||
        track >= trkqual.size() || track >= trk_status.size()) {
        return trackEvents;
    }

    // Now reuse the same logic used earlier to populate a TrackEvent for this one track.
    // (Omitted here for brevity — in practice copy the same code-path used above
    //  but including the extra 2025-specific fields: trkmc_nstup, etc.)
    // For correctness, call the prior makeTrackEvent logic if appropriate or replicate fields.

    // Simplest safe approach: call the non-2025 implementation and then augment if needed.
    // (This trades a tiny bit of overhead for code clarity.)
    trackEvents = makeTrackEvent(trkmcsim, trksegsmc, trkSegsInfo, loopHelixInfo,
                                 nhits, nactive, trkqual, trk_status,
                                 event_num, 0, event_subrun, track_pdg,
                                 sectorNumber, track_fitcon, track_nmatactive,
                                 track_nnullambig, calo_edep, calo_dt);

    // If there is exactly one TrackEvent produced, set the extra 2025 fields from input arrays
    if (!trackEvents.empty()) {
        mu2e::TrackEvent& te = trackEvents[0];
        // safe bounds checks (these arrays are expected to be same size)
        if (track < trkmc_nstup.size()) te.set_trkmc_nstup(trkmc_nstup[track]);
        if (track < trkmc_nstdown.size()) te.set_trkmc_nstdown(trkmc_nstdown[track]);
        if (track < trkmc_nipaup.size()) te.set_trkmc_nipaup(trkmc_nipaup[track]);
        if (track < trkmc_nipadown.size()) te.set_trkmc_nipadown(trkmc_nipadown[track]);

        if (track < trk_nstup.size()) te.set_trk_nstup(trk_nstup[track]);
        if (track < trk_nstdown.size()) te.set_trk_nstdown(trk_nstdown[track]);
        if (track < trk_nipaup.size()) te.set_trk_nipaup(trk_nipaup[track]);
        if (track < trk_nipadown.size()) te.set_trk_nipadown(trk_nipadown[track]);
        if (track < trk_opainter.size()) te.set_trk_opainter(trk_opainter[track] ? -2 : 0);
    }

    return trackEvents;
}

std::vector<mu2e::TrackEvent> printSimInfo(const std::vector<std::vector<mu2e::SimInfo>>& trkmcsim, int event_num, int event_subrun)
{
    const bool debug = true;
    std::vector<mu2e::TrackEvent> trackEvents;

    if (!debug) return trackEvents;

    if ((event_num == 179399 && event_subrun == 9935) ||
        (event_num == 24297 && event_subrun == 55948) ||
        (event_num == 367451 && event_subrun == 4157)) {

        std::cout << "printSimInfo for event " << event_num << " subrun " << event_subrun << std::endl;
        for (size_t idx = 0; idx < trkmcsim.size(); ++idx) {
            const auto& genealogy = trkmcsim[idx];
            for (size_t pidx = 0; pidx < genealogy.size(); ++pidx) {
                const auto& g = genealogy[pidx];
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

    if (static_cast<int>(trkpid_cut) == 0) {
        for (const auto& te : trackEvents) {
            if (te.get_trkpid() == requested_trkpid) result.push_back(te);
        }
    } else {
        result = trackEvents;
    }

    return result;
}