// ============================================================================
// TrackEvent.hh
//
// Author: Natalie Harrison
// Reorganization and documentation updates: GitHub Copilot
// Last edited: 2026-10-23
// ============================================================================
#ifndef TRACKEVENT_HH
#define TRACKEVENT_HH

#include <cstdint>
#include <vector>
#include <cmath>

#include "EventNtuple/inc/RootVectors.hh"

namespace mu2e {

class TrackEvent {
public:
  TrackEvent() = default;

  //======================================================================
  // Core track identity
  //======================================================================
  void set_charge(int value) { charge_ = value; }                 // Reconstructed charge
  int  get_charge() const { return charge_; }

  void set_pfront(float value) { pfront_ = value; }               // Front-face momentum estimate
  float get_pfront() const { return pfront_; }

  void set_track_pdg(int value) { m_track_pdg = value; }          // PDG ID for associated track fit hypothesis
  int  get_track_pdg() const { return m_track_pdg; }

  void set_trk_status(int value) { m_trk_status = value; }        // Track status bit/flag
  int  get_trk_status() const { return m_trk_status; }

  void set_trk_goodfit(int value) { m_trk_goodfit = value; }      // Good-fit flag
  int  get_trk_goodfit() const { return m_trk_goodfit; }

  void set_pass_entrance(int value) { m_pass_entrance = value; }  // Does track pass through entrance?
  int  get_pass_entrance() const { return m_pass_entrance; }

  void set_upstream(int value) { m_upstream = value; }            // if the upstream criteria are met, you can set this flag with an integer value indicating upstream or not
  int  get_upstream() const { return m_upstream; }

  void set_upstream_veto(int value) { m_upstream_veto = value; }  // Upstream veto decision
  int  get_upstream_veto() const { return m_upstream_veto; }

  void set_no_multi_trk_veto(int value) { m_no_multi_trk_veto = value; } // Multiplicity veto pass
  int  get_no_multi_trk_veto() const { return m_no_multi_trk_veto; }

  //======================================================================
  // Event-level metadata
  //======================================================================
  void set_event_num(int value) { m_event_num = value; }          // Event number
  int  get_event_num() const { return m_event_num; }

  void set_event_subrun(int value) { m_event_subrun = value; }    // Subrun number
  int  get_event_subrun() const { return m_event_subrun; }

  //======================================================================
  // Candidate PID and fit quality
  //======================================================================
  void set_trkpid(int value) { m_trkpid = value; }                // Track PID class
  int  get_trkpid() const { return m_trkpid; }

  void set_trkpid_score(float value) { m_trkpid_score = value; }  // PID score/discriminant
  float get_trkpid_score() const { return m_trkpid_score; }

  void set_trkqual(float value) { m_trkqual = value; }            // Overall track quality
  float get_trkqual() const { return m_trkqual; }

  void set_trk_fitcon(float value) { m_trk_fitcon = value; }      // Fit consistency/probability
  float get_trk_fitcon() const { return m_trk_fitcon; }


  //======================================================================
  // Reco/MC momentum and fitted state
  //======================================================================
  void set_trk_mom_entrance(float value) { m_trk_mom_entrance = value; } // Reco momentum at entrance
  float get_trk_mom_entrance() const { return m_trk_mom_entrance; }

  void set_trk_mom_center(float value) { m_trk_mom_center = value; }     // Reco momentum near center
  float get_trk_mom_center() const { return m_trk_mom_center; }

  void set_trk_mom_exit(float value) { m_trk_mom_exit = value; }         // Reco momentum at exit
  float get_trk_mom_exit() const { return m_trk_mom_exit; }

  void set_mc_mom_entrance(float value) { m_mc_mom_entrance = value; }   // MC truth momentum at entrance
  float get_mc_mom_entrance() const { return m_mc_mom_entrance; }

  void set_mc_mom_exit(float value) { m_mc_mom_exit = value; }           // MC truth momentum at exit
  float get_mc_mom_exit() const { return m_mc_mom_exit; }

  void set_trkfit_mom(XYZVectorF value) { m_trkfit_mom = value; }        // Fitted momentum vector
  XYZVectorF get_trkfit_mom() const { return m_trkfit_mom; }

  void set_trkfit_pos(XYZVectorF value) { m_trkfit_pos = value; }        // Fitted position vector
  XYZVectorF get_trkfit_pos() const { return m_trkfit_pos; }

  void set_trkfit_time(float value) { m_trkfit_time = value; }           // Fitted time
  float get_trkfit_time() const { return m_trkfit_time; }

  void set_trkfit_momerr(float value) { m_trkfit_momerr = value; }       // Momentum uncertainty
  float get_trkfit_momerr() const { return m_trkfit_momerr; }

  void set_mc_trkfit_mom(XYZVectorF value) { m_mc_trkfit_mom = value; }        // Fitted mc momentum vector 
  XYZVectorF get_mc_trkfit_mom() const { return m_mc_trkfit_mom; }

  void set_mc_trkfit_pos(XYZVectorF value) { m_mc_trkfit_pos = value; }        // Fitted mc_position vector      
  XYZVectorF get_mc_trkfit_pos() const { return m_mc_trkfit_pos; }

  void set_mc_trkfit_time(float value) { m_mc_trkfit_time = value; }           // Fitted mc_time                 
  float get_mc_trkfit_time() const { return m_mc_trkfit_time; }

  void set_mc_trkfit_momerr(float value) { m_mc_trkfit_momerr = value; }       // Momentum mc uncertainty       
  float get_mc_trkfit_momerr() const { return m_mc_trkfit_momerr; }


  
  //======================================================================
  // Loop-helix parameterization
  //======================================================================
  void set_loophelix_maxr(float value) { m_loophelix_maxr = value; }     // Maximum radial extent
  float get_loophelix_maxr() const { return m_loophelix_maxr; }

  void set_loophelix_rad(float value) { m_loophelix_rad = value; }       // Helix radius
  float get_loophelix_rad() const { return m_loophelix_rad; }

  void set_loophelix_lam(float value) { m_loophelix_lam = value; }       // Helix lambda
  float get_loophelix_lam() const { return m_loophelix_lam; }

  void set_loophelix_cx(float value) { m_loophelix_cx = value; }         // Helix center x
  float get_loophelix_cx() const { return m_loophelix_cx; }

  void set_loophelix_cy(float value) { m_loophelix_cy = value; }         // Helix center y
  float get_loophelix_cy() const { return m_loophelix_cy; }

  void set_loophelix_phi0(float value) { m_loophelix_phi0 = value; }     // Initial azimuth
  float get_loophelix_phi0() const { return m_loophelix_phi0; }

  void set_loophelix_t0(float value) { m_loophelix_t0 = value; }         // Helix time offset
  float get_loophelix_t0() const { return m_loophelix_t0; }

  void set_t0err(float value) { m_t0err = value; }                // Time-zero uncertainty                
  float get_t0err() const { return m_t0err; }

  void set_lh_t0err(float value) { m_lh_t0err = value; }          // Likelihood-based t0 uncertain evaluated at MIDDLE of tracker                                                                                  
  float get_lh_t0err() const { return m_lh_t0err; }
  
  void set_loophelix_d0(float value) { m_loophelix_d0 = value; }         // Impact parameter-like term
  float get_loophelix_d0() const { return m_loophelix_d0; }

  void set_loophelix_tanDip(float value) { m_loophelix_tanDip = value; } // tan(dip angle)
  float get_loophelix_tanDip() const { return m_loophelix_tanDip; }

  void set_loophelix_raderr(float value) { m_loophelix_raderr = value; } // Radius uncertainty
  float get_loophelix_raderr() const { return m_loophelix_raderr; }

  void set_loophelix_lamerr(float value) { m_loophelix_lamerr = value; } // Lambda uncertainty
  float get_loophelix_lamerr() const { return m_loophelix_lamerr; }

  void set_loophelix_cxerr(float value) { m_loophelix_cxerr = value; }   // Center x uncertainty
  float get_loophelix_cxerr() const { return m_loophelix_cxerr; }

  void set_loophelix_cyerr(float value) { m_loophelix_cyerr = value; }   // Center y uncertainty
  float get_loophelix_cyerr() const { return m_loophelix_cyerr; }

  void set_loophelix_phi0err(float value) { m_loophelix_phi0err = value; } // phi0 uncertainty
  float get_loophelix_phi0err() const { return m_loophelix_phi0err; }

  //======================================================================
  // Entrance-fit coordinates
  //======================================================================
  void set_trkfit_entrance_x(float value) { m_trkfit_entrance_x = value; } // Entrance x
  float get_trkfit_entrance_x() const { return m_trkfit_entrance_x; }

  void set_trkfit_entrance_y(float value) { m_trkfit_entrance_y = value; } // Entrance y
  float get_trkfit_entrance_y() const { return m_trkfit_entrance_y; }

  void set_trkfit_entrance_z(float value) { m_trkfit_entrance_z = value; } // Entrance z
  float get_trkfit_entrance_z() const { return m_trkfit_entrance_z; }

  //======================================================================
  // Calorimeter and timing residuals
  //======================================================================
  void set_calo_E(float value) { m_calo_E = value; }               // Matched calorimeter energy - energy of the calorimeter deposition matched to the track.
  float get_calo_E() const { return m_calo_E; }

  void set_calo_dt(float value) { m_calo_dt = value; }             // Track-calo time difference
  float get_calo_dt() const { return m_calo_dt; }


  //=====================================================================
  // CRV related quantities
  //=====================================================================
  void set_sector_number(int value) { m_sector_number = value; } // CRV sector number 
  int get_sector_number() const { return m_sector_number; }
  
  void set_min_dT(float value) { m_min_dT = value; }               // Minimum timing residual for all coincidences in an event where dT = time at entrance of tracker - time of coincidence
  float get_min_dT() const { return m_min_dT; }

  void set_absolute_min_dT(float value) { m_absolute_min_dT = value; } // |minimum timing residual|
  float get_absolute_min_dT() const { return m_absolute_min_dT; }

  // Planes are crvmcplanesummary or crvmcsummaryplane (I don't remember) but are planes implemented to track cosmic rays intersection with the plane. You can track the position distribution of cosmics at that plane and if you are exploring placing modules there and assume an 100% efficiency at detecting cosmic muons, you can determine the efficiency of placing modules on that plane
  void set_plane_primary_x(float value) { m_plane_primary_x = value; } // Primary point x              
  float get_plane_primary_x() const { return m_plane_primary_x; }

  void set_plane_primary_y(float value) { m_plane_primary_y = value; } // Primary point y               
  float get_plane_primary_y() const { return m_plane_primary_y; }

  void set_plane_primary_z(float value) { m_plane_primary_z = value; } // Primary point z                
  float get_plane_primary_z() const { return m_plane_primary_z; }

  void set_plane_pos_x(float value) { m_plane_pos_x = value; }         // Plane position x               
  float get_plane_pos_x() const { return m_plane_pos_x; }

  void set_plane_pos_y(float value) { m_plane_pos_y = value; }         // Plane position y              
  float get_plane_pos_y() const { return m_plane_pos_y; }

  void set_plane_pos_z(float value) { m_plane_pos_z = value; }         // Plane position z             
  float get_plane_pos_z() const { return m_plane_pos_z; }

  void set_plane_pdgId(float value) { m_plane_pdgId = value; }         // Plane primary PDG ID             
  float get_plane_pdgId() const { return m_plane_pdgId; }

  void set_plane_primaryE(float value) { m_plane_primaryE = value; }   // Plane primary E
  float get_plane_primaryE() const { return m_plane_primaryE; }

  void set_plane_KE(float value) { m_plane_KE = value; }               // Plane KE
  float get_plane_KE() const { return m_plane_KE; } 

  
  //======================================================================
  // Track Hit counters / and optional per-track flags
  //======================================================================
  void set_nactive0(int value) { m_nactive0 = value; }             // Active hits count
  int  get_nactive0() const { return m_nactive0; }

  void set_nhits0(int value) { m_nhits0 = value; }                 // Total hits count
  int  get_nhits0() const { return m_nhits0; }

  void set_trk_nmatactive0(int value) { m_nmatactive0 = value; }   // Matched active hits
  int  get_trk_nmatactive0() const { return m_nmatactive0; }

  void set_trk_nnullambig0(int value) { m_nnullambig0 = value; }   // Null-ambiguity hit count
  int  get_trk_nnullambig0() const { return m_nnullambig0; }

  void set_hit_count(int value) { m_hit_count = value; }          // Number of hits used       
  int  get_hit_count() const { return m_hit_count; }
 
  void set_st_boundary(bool v) { st_boundary = v; }                // Near/at stopping target boundary
  bool get_st_boundary() const { return st_boundary; }

  void set_trk_tsdainter(int v) { trk_tsdainter = v; }             // Tracker/TSDA intersection flag
  int  get_trk_tsdainter() const { return trk_tsdainter; }

  void set_trkmc_nstup(int value) { m_trkmc_nstup = value; }       // MC upstream ST crossings
  int  get_trkmc_nstup() const { return m_trkmc_nstup; }

  void set_trkmc_nstdown(int value) { m_trkmc_nstdown = value; }   // MC downstream ST crossings
  int  get_trkmc_nstdown() const { return m_trkmc_nstdown; }

  void set_trkmc_nipaup(int value) { m_trkmc_nipaup = value; }     // MC upstream IPA crossings
  int  get_trkmc_nipaup() const { return m_trkmc_nipaup; }

  void set_trkmc_nipadown(int value) { m_trkmc_nipadown = value; } // MC downstream IPA crossings
  int  get_trkmc_nipadown() const { return m_trkmc_nipadown; }

  void set_trkmc_opainter(int value) { m_trkmc_opainter = value; } // MC OPA intersection count/flag
  int  get_trkmc_opainter() const { return m_trkmc_opainter; }

  void set_trk_nstup(int value) { m_trk_nstup = value; }           // Reco upstream ST crossings
  int  get_trk_nstup() const { return m_trk_nstup; }

  void set_trk_nstdown(int value) { m_trk_nstdown = value; }       // Reco downstream ST crossings
  int  get_trk_nstdown() const { return m_trk_nstdown; }

  void set_trk_nipaup(int value) { m_trk_nipaup = value; }         // Reco upstream IPA crossings
  int  get_trk_nipaup() const { return m_trk_nipaup; }

  void set_trk_nipadown(int value) { m_trk_nipadown = value; }     // Reco downstream IPA crossings
  int  get_trk_nipadown() const { return m_trk_nipadown; }

  void set_trk_opainter(int value) { m_trk_opainter = value; }     // Reco OPA intersection count/flag
  int  get_trk_opainter() const { return m_trk_opainter; }

  //======================================================================
  // MC matching and ancestry
  //======================================================================
  void set_sim_matched_hits(int value) { m_sim_matched_hits = value; }             // Total sim-matched hits
  int  get_sim_matched_hits() const { return m_sim_matched_hits; }

  void set_sim_active_matched_hits(int value) { m_sim_active_matched_hits = value; } // Active sim-matched hits
  int  get_sim_active_matched_hits() const { return m_sim_active_matched_hits; }

  void set_sim_rank(int value) { m_sim_rank = value; }                             // Match rank
  int  get_sim_rank() const { return m_sim_rank; }

  void set_sim_pdg_parent(int value) { m_sim_pdg_parent = value; }                 // Parent PDG ID
  int  get_sim_pdg_parent() const { return m_sim_pdg_parent; }

  void set_sim_pdg_parent_mom(float value) { m_sim_pdg_parent_mom = value; }       // Parent momentum
  float get_sim_pdg_parent_mom() const { return m_sim_pdg_parent_mom; }

  void set_sim_pdg_child(int value) { m_sim_pdg_child = value; }                    // PDG ID of track parent
  int  get_sim_pdg_child() const { return m_sim_pdg_child; }

  void set_sim_startCode(int value) { m_sim_startCode = value; }                    // Sim start process code
  int  get_sim_startCode() const { return m_sim_startCode; }

  void set_sim_stopCode(int value) { m_sim_stopCode = value; }                      // Sim stop process code
  int  get_sim_stopCode() const { return m_sim_stopCode; }

  void set_sim_gen(int value) { m_sim_gen = value; }                                // Generator index / generation
  int  get_sim_gen() const { return m_sim_gen; }

  void set_sim_parent_x(float value) { m_sim_parent_x = value; }                    // Parent x
  float get_sim_parent_x() const { return m_sim_parent_x; }

  void set_sim_parent_y(float value) { m_sim_parent_y = value; }                    // Parent y
  float get_sim_parent_y() const { return m_sim_parent_y; }

  void set_sim_parent_z(float value) { m_sim_parent_z = value; }                    // Parent z
  float get_sim_parent_z() const { return m_sim_parent_z; }

  //======================================================================
  // Legacy / compatibility fields
  //======================================================================
  void set_anyPosZ(int value) { m_anyPosZ = value; }                   // Legacy upstream selection flag
  int  get_anyPosZ() const { return m_anyPosZ; }

  void set_UpstreamRecoZ(int value) { m_UpstreamRecoZ = value; }       // Legacy reco upstream-Z flag
  int  get_UpstreamRecoZ() const { return m_UpstreamRecoZ; }

  void set_UpstreamMCZ(int value) { m_UpstreamMCZ = value; }           // Legacy MC upstream-Z flag
  int  get_UpstreamMCZ() const { return m_UpstreamMCZ; }

  void set_UpstreamTrackerOnlyRecoZ(int value) { m_UpstreamTrackerOnlyRecoZ = value; } // Tracker-only reco flag
  int  get_UpstreamTrackerOnlyRecoZ() const { return m_UpstreamTrackerOnlyRecoZ; }

  void set_UpstreamTrackerOnlyMCZ(int value) { m_UpstreamTrackerOnlyMCZ = value; }      // Tracker-only MC flag
  int  get_UpstreamTrackerOnlyMCZ() const { return m_UpstreamTrackerOnlyMCZ; }

private:
  // Core track identity
  int   charge_ = 0;
  float pfront_ = -999.f;

  int m_track_pdg = -1;
  int m_trk_status = -1;
  int m_trk_goodfit = -1;
  int m_pass_entrance = -1;
  int m_upstream = -1;
  int m_upstream_veto = -1;
  int m_no_multi_trk_veto = -1;

  // Event-level metadata
  int m_event_num = -1;
  int m_event_subrun = -1;
  int m_sector_number = -1;

  // Candidate PID and fit quality
  int   m_trkpid = -1;
  float m_trkpid_score = -999.f;
  float m_trkqual = -999.f;
  float m_trk_fitcon = -999.f;
  float m_t0err = -999.f;
  float m_lh_t0err = -999.f;
  int   m_hit_count = -1;

  // Reco/MC momentum and fitted state
  float      m_trk_mom_entrance = -999.f;
  float      m_trk_mom_center = -999.f;
  float      m_trk_mom_exit = -999.f;
  float      m_mc_mom_entrance = -999.f;
  float      m_mc_mom_exit = -999.f;
  XYZVectorF m_trkfit_mom = XYZVectorF();
  XYZVectorF m_trkfit_pos = XYZVectorF();
  float      m_trkfit_time = -999.f;
  float      m_trkfit_momerr = -999.f;
  XYZVectorF m_mc_trkfit_mom = XYZVectorF();
  XYZVectorF m_mc_trkfit_pos = XYZVectorF();
  float      m_mc_trkfit_time = -999.f;
  float      m_mc_trkfit_momerr = -999.f;
  
  // Loop-helix parameterization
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

  // Entrance-fit coordinates
  float m_trkfit_entrance_x = -999.f;
  float m_trkfit_entrance_y = -999.f;
  float m_trkfit_entrance_z = -999.f;

  // Calorimeter and timing residuals
  float m_calo_E = -999.f;
  float m_calo_dt = -999.f;
  float m_min_dT = -999.f;
  float m_absolute_min_dT = -999.f;

  // Hit counters / activity
  int m_nactive0 = -1;
  int m_nhits0 = -1;
  int m_nmatactive0 = -1;
  int m_nnullambig0 = -1;

  // Optional per-track flags and counters
  int  m_trkmc_nstup = -1;
  int  m_trkmc_nstdown = -1;
  int  m_trkmc_nipaup = -1;
  int  m_trkmc_nipadown = -1;
  int  m_trkmc_opainter = -1;
  bool st_boundary = false;
  int  trk_tsdainter = 0;
  int  m_trk_nstup = -1;
  int  m_trk_nstdown = -1;
  int  m_trk_nipaup = -1;
  int  m_trk_nipadown = -1;
  int  m_trk_opainter = -1;

  // MC matching and ancestry
  int   m_sim_matched_hits = -1;
  int   m_sim_active_matched_hits = -1;
  int   m_sim_rank = -1;
  int   m_sim_pdg_parent = -1;
  int   m_sim_pdg_child = -1;
  int   m_sim_startCode = -1;
  int   m_sim_stopCode = -1;
  int   m_sim_gen = -1;
  float m_sim_parent_x = -999.f;
  float m_sim_parent_y = -999.f;
  float m_sim_parent_z = -999.f;
  float m_sim_pdg_parent_mom = -999.f;

  // Plane / geometry sampling
  float m_plane_primary_x = -999.f;
  float m_plane_primary_y = -999.f;
  float m_plane_primary_z = -999.f;
  float m_plane_pos_x = -999.f;
  float m_plane_pos_y = -999.f;
  float m_plane_pos_z = -999.f;
  int m_plane_pdgId = -9999;
  float m_plane_primaryE = -999.f;
  float m_plane_KE = -999.f;
  
  // Legacy / compatibility fields
  int m_anyPosZ = -1;
  int m_UpstreamRecoZ = -1;
  int m_UpstreamMCZ = -1;
  int m_UpstreamTrackerOnlyRecoZ = -1;
  int m_UpstreamTrackerOnlyMCZ = -1;
};

} // namespace mu2e

#endif // TRACKEVENT_HH
