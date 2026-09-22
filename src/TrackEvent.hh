// TrackEvent.hh
#ifndef TRACKEVENT_HH
#define TRACKEVENT_HH

#include <vector>
#include <cstdint>
#include <cmath>

#include "mu2e_namespace.hh"

namespace mu2e {

class TrackEvent {
public:
    TrackEvent() = default;

    // ----------------------------------------------------------------------
    // Basic track info
    // ----------------------------------------------------------------------
    void set_charge(int value) { charge_ = value; }
    int get_charge() const { return charge_; }

    void set_pfront(float value) { pfront_ = value; }
    float get_pfront() const { return pfront_; }

    void set_track_pdg(int value) { m_track_pdg = value; }
    int get_track_pdg() const { return m_track_pdg; }

    void set_trk_status(int value) { m_trk_status = value; }
    int get_trk_status() const { return m_trk_status; }

    void set_trk_goodfit(int value) { m_trk_goodfit = value; }
    int get_trk_goodfit() const { return m_trk_goodfit; }

    void set_pass_entrance(int value) { m_pass_entrance = value; }

int get_pass_entrance() const { return m_pass_entrance; }

void set_upstream(int value) { m_upstream = value; }
int get_upstream() const { return m_upstream; }

void set_upstream_veto(int value) { m_upstream_veto = value; }
int get_upstream_veto() const { return m_upstream_veto; }

void set_no_multi_trk_veto(int value) { m_no_multi_trk_veto = value; }
int get_no_multi_trk_veto() const { return m_no_multi_trk_veto; }

// ----------------------------------------------------------------------
// Event-level metadata
// ----------------------------------------------------------------------
void set_event_num(int value) { m_event_num = value; }
int get_event_num() const { return m_event_num; }

void set_event_subrun(int value) { m_event_subrun = value; }
int get_event_subrun() const { return m_event_subrun; }

void set_sector_number(int value) { m_sector_number = value; }
int get_sector_number() const { return m_sector_number; }

// ----------------------------------------------------------------------
// Candidate PID and quality
// ----------------------------------------------------------------------
void set_trkpid(int value) { m_trkpid = value; }
int get_trkpid() const { return m_trkpid; }

void set_trkpid_score(float value) { m_trkpid_score = value; }
float get_trkpid_score() const { return m_trkpid_score; }

void set_trkqual(float value) { m_trkqual = value; }
float get_trkqual() const { return m_trkqual; }

void set_trk_fitcon(float value) { m_trk_fitcon = value; }
float get_trk_fitcon() const { return m_trk_fitcon; }

void set_t0err(float value) { m_t0err = value; }
float get_t0err() const { return m_t0err; }

void set_lh_t0err(float value) { m_lh_t0err = value; }
float get_lh_t0err() const { return m_lh_t0err; }

void set_hit_count(int value) { m_hit_count = value; }
int get_hit_count() const { return m_hit_count; }

// ----------------------------------------------------------------------
// Reco momentum and fit quantities
// ----------------------------------------------------------------------
void set_trk_mom_entrance(float value) { m_trk_mom_entrance = value; }
float get_trk_mom_entrance() const { return m_trk_mom_entrance; }

void set_trk_mom_center(float value) { m_trk_mom_center = value; }
float get_trk_mom_center() const { return m_trk_mom_center; }

void set_trk_mom_exit(float value) { m_trk_mom_exit = value; }
float get_trk_mom_exit() const { return m_trk_mom_exit; }

void set_mc_mom_entrance(float value) { m_mc_mom_entrance = value; }
float get_mc_mom_entrance() const { return m_mc_mom_entrance; }

void set_mc_mom_exit(float value) { m_mc_mom_exit = value; }
float get_mc_mom_exit() const { return m_mc_mom_exit; }

void set_trkfit_mom(XYZVectorF value) { m_trkfit_mom = value; }
XYZVectorF get_trkfit_mom() const { return m_trkfit_mom; }

void set_trkfit_pos(XYZVectorF value) { m_trkfit_pos = value; }
XYZVectorF get_trkfit_pos() const { return m_trkfit_pos; }

void set_trkfit_time(float value) { m_trkfit_time = value; }
float get_trkfit_time() const { return m_trkfit_time; }

void set_trkfit_momerr(float value) { m_trkfit_momerr = value; }
float get_trkfit_momerr() const { return m_trkfit_momerr; }

// ----------------------------------------------------------------------
// Loop helix quantities
// ----------------------------------------------------------------------
void set_loophelix_maxr(float value) { m_loophelix_maxr = value; }
float get_loophelix_maxr() const { return m_loophelix_maxr; }

void set_loophelix_rad(float value) { m_loophelix_rad = value; }
float get_loophelix_rad() const { return m_loophelix_rad; }

void set_loophelix_lam(float value) { m_loophelix_lam = value; }
float get_loophelix_lam() const { return m_loophelix_lam; }

void set_loophelix_cx(float value) { m_loophelix_cx = value; }
float get_loophelix_cx() const { return m_loophelix_cx; }

void set_loophelix_cy(float value) { m_loophelix_cy = value; }
float get_loophelix_cy() const { return m_loophelix_cy; }

void set_loophelix_phi0(float value) { m_loophelix_phi0 = value; }
float get_loophelix_phi0() const { return m_loophelix_phi0; }

void set_loophelix_t0(float value) { m_loophelix_t0 = value; }
float get_loophelix_t0() const { return m_loophelix_t0; }

void set_loophelix_d0(float value) { m_loophelix_d0 = value; }
float get_loophelix_d0() const { return m_loophelix_d0; }

void set_loophelix_tanDip(float value) { m_loophelix_tanDip = value; }
float get_loophelix_tanDip() const { return m_loophelix_tanDip; }

void set_loophelix_raderr(float value) { m_loophelix_raderr = value; }
float get_loophelix_raderr() const { return m_loophelix_raderr; }

void set_loophelix_lamerr(float value) { m_loophelix_lamerr = value; }
float get_loophelix_lamerr() const { return m_loophelix_lamerr; }

void set_loophelix_cxerr(float value) { m_loophelix_cxerr = value; }
float get_loophelix_cxerr() const { return m_loophelix_cxerr; }

void set_loophelix_cyerr(float value) { m_loophelix_cyerr = value; }
float get_loophelix_cyerr() const { return m_loophelix_cyerr; }

void set_loophelix_phi0err(float value) { m_loophelix_phi0err = value; }
float get_loophelix_phi0err() const { return m_loophelix_phi0err; }

// ----------------------------------------------------------------------
// Entrance-fit quantities
// ----------------------------------------------------------------------
void set_trkfit_entrance_x(float value) { m_trkfit_entrance_x = value; }
float get_trkfit_entrance_x() const { return m_trkfit_entrance_x; }

void set_trkfit_entrance_y(float value) { m_trkfit_entrance_y = value; }
float get_trkfit_entrance_y() const { return m_trkfit_entrance_y; }

void set_trkfit_entrance_z(float value) { m_trkfit_entrance_z = value; }
float get_trkfit_entrance_z() const { return m_trkfit_entrance_z; }

// ----------------------------------------------------------------------
// CRV and timing
// ----------------------------------------------------------------------
void set_calo_E(float value) { m_calo_E = value; }
float get_calo_E() const { return m_calo_E; }

void set_calo_dt(float value) { m_calo_dt = value; }
float get_calo_dt() const { return m_calo_dt; }

void set_min_dT(float value) { m_min_dT = value; }
float get_min_dT() const { return m_min_dT; }

void set_absolute_min_dT(float value) { m_absolute_min_dT = value; }
float get_absolute_min_dT() const { return m_absolute_min_dT; }

// ----------------------------------------------------------------------
// Hit counters and active fractions
// ----------------------------------------------------------------------
void set_nactive0(int value) { m_nactive0 = value; }
int get_nactive0() const { return m_nactive0; }

void set_nhits0(int value) { m_nhits0 = value; }
int get_nhits0() const { return m_nhits0; }

void set_trk_nmatactive0(int value) { m_nmatactive0 = value; }
int get_trk_nmatactive0() const { return m_nmatactive0; }

void set_trk_nnullambig0(int value) { m_nnullambig0 = value; }
int get_trk_nnullambig0() const { return m_nnullambig0; }

// ----------------------------------------------------------------------
// Optional per-track arrays
// ----------------------------------------------------------------------

void set_st_boundary(bool v) { st_boundary = v; }
bool get_st_boundary() const { return st_boundary; }

void set_trk_tsdainter(int v) { trk_tsdainter = v; }
  int  get_trk_tsdainter() const { return trk_tsdainter; }
  
void set_trkmc_nstup(int value) { m_trkmc_nstup = value; }
int get_trkmc_nstup() const { return m_trkmc_nstup; }

void set_trkmc_nstdown(int value) { m_trkmc_nstdown = value; }
int get_trkmc_nstdown() const { return m_trkmc_nstdown; }

void set_trkmc_nipaup(int value) { m_trkmc_nipaup = value; }
int get_trkmc_nipaup() const { return m_trkmc_nipaup; }

void set_trkmc_nipadown(int value) { m_trkmc_nipadown = value; }
int get_trkmc_nipadown() const { return m_trkmc_nipadown; }

void set_trkmc_opainter(int value) { m_trkmc_opainter = value; }
int get_trkmc_opainter() const { return m_trkmc_opainter; }

void set_trk_nstup(int value) { m_trk_nstup = value; }
int get_trk_nstup() const { return m_trk_nstup; }

void set_trk_nstdown(int value) { m_trk_nstdown = value; }
int get_trk_nstdown() const { return m_trk_nstdown; }

void set_trk_nipaup(int value) { m_trk_nipaup = value; }
int get_trk_nipaup() const { return m_trk_nipaup; }

void set_trk_nipadown(int value) { m_trk_nipadown = value; }
int get_trk_nipadown() const { return m_trk_nipadown; }

void set_trk_opainter(int value) { m_trk_opainter = value; }
int get_trk_opainter() const { return m_trk_opainter; }

// ----------------------------------------------------------------------
// Upstream/MC relationships
// ----------------------------------------------------------------------
void set_sim_matched_hits(int value) { m_sim_matched_hits = value; }
int get_sim_matched_hits() const { return m_sim_matched_hits; }

void set_sim_active_matched_hits(int value) { m_sim_active_matched_hits = value; }
int get_sim_active_matched_hits() const { return m_sim_active_matched_hits; }

void set_sim_rank(int value) { m_sim_rank = value; }
int get_sim_rank() const { return m_sim_rank; }

void set_sim_pdg_parent(int value) { m_sim_pdg_parent = value; }
int get_sim_pdg_parent() const { return m_sim_pdg_parent; }

void set_sim_pdg_parent_mom(float value) { m_sim_pdg_parent_mom = value; }
float get_sim_pdg_parent_mom() const { return m_sim_pdg_parent_mom; }

void set_sim_pdg_child(int value) { m_sim_pdg_child = value; }
int get_sim_pdg_child() const { return m_sim_pdg_child; }

void set_sim_startCode(int value) { m_sim_startCode = value; }
int get_sim_startCode() const { return m_sim_startCode; }

void set_sim_stopCode(int value) { m_sim_stopCode = value; }
int get_sim_stopCode() const { return m_sim_stopCode; }

void set_sim_gen(int value) { m_sim_gen = value; }
int get_sim_gen() const { return m_sim_gen; }

void set_sim_parent_x(float value) { m_sim_parent_x = value; }
float get_sim_parent_x() const { return m_sim_parent_x; }

void set_sim_parent_y(float value) { m_sim_parent_y = value; }
float get_sim_parent_y() const { return m_sim_parent_y; }

void set_sim_parent_z(float value) { m_sim_parent_z = value; }
float get_sim_parent_z() const { return m_sim_parent_z; }

// ----------------------------------------------------------------------
// Plane/geometry info
// ----------------------------------------------------------------------
void set_plane_primary_x(float value) { m_plane_primary_x = value; }
float get_plane_primary_x() const { return m_plane_primary_x; }

void set_plane_primary_y(float value) { m_plane_primary_y = value; }
float get_plane_primary_y() const { return m_plane_primary_y; }

void set_plane_primary_z(float value) { m_plane_primary_z = value; }
float get_plane_primary_z() const { return m_plane_primary_z; }

void set_plane_pos_x(float value) { m_plane_pos_x = value; }
float get_plane_pos_x() const { return m_plane_pos_x; }

void set_plane_pos_y(float value) { m_plane_pos_y = value; }
float get_plane_pos_y() const { return m_plane_pos_y; }

void set_plane_pos_z(float value) { m_plane_pos_z = value; }
float get_plane_pos_z() const { return m_plane_pos_z; }

// ----------------------------------------------------------------------
// Extra compatibility fields
// ----------------------------------------------------------------------
void set_anyPosZ(int value) { m_anyPosZ = value; }
int get_anyPosZ() const { return m_anyPosZ; }

void set_UpstreamRecoZ(int value) { m_UpstreamRecoZ = value; }
int get_UpstreamRecoZ() const { return m_UpstreamRecoZ; }

void set_UpstreamMCZ(int value) { m_UpstreamMCZ = value; }
int get_UpstreamMCZ() const { return m_UpstreamMCZ; }

void set_UpstreamTrackerOnlyRecoZ(int value) { m_UpstreamTrackerOnlyRecoZ = value; }
int get_UpstreamTrackerOnlyRecoZ() const { return m_UpstreamTrackerOnlyRecoZ; }

void set_UpstreamTrackerOnlyMCZ(int value) { m_UpstreamTrackerOnlyMCZ = value; }
int get_UpstreamTrackerOnlyMCZ() const { return m_UpstreamTrackerOnlyMCZ; }

private:
int charge_ = 0;
float pfront_ = -999.f;

int m_track_pdg = -1;
int m_trk_status = -1;
int m_trk_goodfit = -1;
int m_pass_entrance = -1;
int m_upstream = -1;
int m_upstream_veto = -1;
int m_no_multi_trk_veto = -1;

int m_event_num = -1;
int m_event_subrun = -1;
int m_sector_number = -1;

int m_trkpid = -1;
float m_trkpid_score = -999.f;
float m_trkqual = -999.f;
float m_trk_fitcon = -999.f;
float m_t0err = -999.f;
float m_lh_t0err = -999.f;
int m_hit_count = -1;

float m_trk_mom_entrance = -999.f;
float m_trk_mom_center = -999.f;
float m_trk_mom_exit = -999.f;
float m_mc_mom_entrance = -999.f;
float m_mc_mom_exit = -999.f;

XYZVectorF m_trkfit_mom = XYZVectorF();
XYZVectorF m_trkfit_pos = XYZVectorF();
float m_trkfit_time = -999.f;
float m_trkfit_momerr = -999.f;

float m_loophelix_maxr = -999.f;
float m_loophelix_rad = -999.f;
float m_loophelix_lam = -999.f;
float m_loophelix_cx = -999.f;
float m_loophelix_cy = -999.f;
float m_loophelix_phi0 = -999.f;
float m_loophelix_t0 = -999.f;
float m_loophelix_d0 = -999.f;
float m_loophelix_tanDip = -999.f;
float m_loophelix_raderr = -999.f;
float m_loophelix_lamerr = -999.f;
float m_loophelix_cxerr = -999.f;
float m_loophelix_cyerr = -999.f;
float m_loophelix_phi0err = -999.f;

float m_trkfit_entrance_x = -999.f;
float m_trkfit_entrance_y = -999.f;
float m_trkfit_entrance_z = -999.f;

float m_calo_E = -999.f;
float m_calo_dt = -999.f;
float m_min_dT = -999.f;
float m_absolute_min_dT = -999.f;

int m_nactive0 = -1;
int m_nhits0 = -1;
int m_nmatactive0 = -1;
int m_nnullambig0 = -1;

int m_trkmc_nstup = -1;
int m_trkmc_nstdown = -1;
int m_trkmc_nipaup = -1;
int m_trkmc_nipadown = -1;
int m_trkmc_opainter = -1;

bool st_boundary = false;
int trk_tsdainter = 0;
int m_trk_nstup = -1;
int m_trk_nstdown = -1;
int m_trk_nipaup = -1;
int m_trk_nipadown = -1;
int m_trk_opainter = -1;

int m_sim_matched_hits = -1;
int m_sim_active_matched_hits = -1;
int m_sim_rank = -1;
int m_sim_pdg_parent = -1;
int m_sim_pdg_child = -1;
int m_sim_startCode = -1;
int m_sim_stopCode = -1;
int m_sim_gen = -1;

float m_sim_parent_x = -999.f;
float m_sim_parent_y = -999.f;
float m_sim_parent_z = -999.f;
float m_sim_pdg_parent_mom = -999.f;

float m_plane_primary_x = -999.f;
float m_plane_primary_y = -999.f;
float m_plane_primary_z = -999.f;
float m_plane_pos_x = -999.f;
float m_plane_pos_y = -999.f;
float m_plane_pos_z = -999.f;

int m_anyPosZ = -1;
int m_UpstreamRecoZ = -1;
int m_UpstreamMCZ = -1;
int m_UpstreamTrackerOnlyRecoZ = -1;
int m_UpstreamTrackerOnlyMCZ = -1;
};

} // namespace mu2e

#endif // TRACKEVENT_HH~
