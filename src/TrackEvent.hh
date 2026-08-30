
#ifndef TRACKEVENT_HH
#define TRACKEVENT_HH

#include "mu2e_namespace.hh"

namespace mu2e {

  class TrackEvent{
    
  public:

    int m_no_multi_trk_veto;
    void set_no_multi_trk_veto(int no_multi_trk_veto) { m_no_multi_trk_veto = no_multi_trk_veto; }
    int get_no_multi_trk_veto() const { return m_no_multi_trk_veto; }
    
    float m_min_dT;
    void set_min_dT(float min_dT) { m_min_dT = min_dT; }
    float get_min_dT() const { return m_min_dT; }

    int m_track_pdg;
    void set_track_pdg(int track_pdg) { m_track_pdg = track_pdg; }
    int get_track_pdg() const { return m_track_pdg; }

    int m_pass_entrance;
    void set_pass_entrance(int pass_entrance) { m_pass_entrance = pass_entrance; }
    int get_pass_entrance() const { return m_pass_entrance; }

    float m_absolute_min_dT;
    void set_absolute_min_dT(float absolute_min_dT) { m_absolute_min_dT = absolute_min_dT; }
    float get_absolute_min_dT() const { return m_absolute_min_dT; }
    
    int m_trkmc_nstup;
    void set_trkmc_nstup(int trkmc_nstup) { m_trkmc_nstup = trkmc_nstup; }
    int get_trkmc_nstup() const { return m_trkmc_nstup; }

    int	m_trkmc_nstdown;
    void set_trkmc_nstdown(int trkmc_nstdown) { m_trkmc_nstdown = trkmc_nstdown; }
    int	get_trkmc_nstdown() const	{ return m_trkmc_nstdown; }

    int	m_trkmc_nipaup;
    void set_trkmc_nipaup(int trkmc_nipaup) { m_trkmc_nipaup = trkmc_nipaup; }
    int	get_trkmc_nipaup() const	{ return m_trkmc_nipaup; }

    int m_trkmc_nipadown;
    void set_trkmc_nipadown(int trkmc_nipadown) { m_trkmc_nipadown = trkmc_nipadown; }
    int get_trkmc_nipadown() const       { return m_trkmc_nipadown; }

    int m_trkmc_opainter;
    void set_trkmc_opainter(int trkmc_opainter) { m_trkmc_opainter = trkmc_opainter; }
    int get_trkmc_opainter() const { return m_trkmc_opainter;}

    int m_trk_nstup;
    void set_trk_nstup(int trk_nstup) { m_trk_nstup = trk_nstup; }
    int get_trk_nstup() const { return m_trk_nstup; }

    int m_trk_nstdown;
    void set_trk_nstdown(int trk_nstdown) { m_trk_nstdown = trk_nstdown; }
    int get_trk_nstdown() const       { return m_trk_nstdown; }

    int m_trk_nipaup;
    void set_trk_nipaup(int trk_nipaup) { m_trk_nipaup = trk_nipaup; }
    int get_trk_nipaup() const        { return m_trk_nipaup; }

    int m_trk_nipadown;
    void set_trk_nipadown(int trk_nipadown) { m_trk_nipadown = trk_nipadown; }
    int get_trk_nipadown() const       { return m_trk_nipadown; }

    int	m_trk_opainter;
    void set_trk_opainter(int trk_opainter) { m_trk_opainter = trk_opainter; }
    int	get_trk_opainter() const { return m_trk_opainter;}

    
    int m_anyPosZ;
    void set_anyPosZ(int anyPosZ) { m_anyPosZ = anyPosZ; }
    int get_anyPosZ() const { return m_anyPosZ; }
    
    int m_UpstreamRecoZ;
    void set_UpstreamRecoZ(int UpstreamRecoZ) { m_UpstreamRecoZ = UpstreamRecoZ; }
    int get_UpstreamRecoZ() const { return m_UpstreamRecoZ; }
    
    int m_UpstreamMCZ;
    void set_UpstreamMCZ(int UpstreamMCZ) { m_UpstreamMCZ = UpstreamMCZ; }
    int get_UpstreamMCZ() const { return m_UpstreamMCZ; }


    int m_UpstreamTrackerOnlyRecoZ;
    void set_UpstreamTrackerOnlyRecoZ(int UpstreamTrackerOnlyRecoZ) { m_UpstreamTrackerOnlyRecoZ = UpstreamTrackerOnlyRecoZ; }
    int get_UpstreamTrackerOnlyRecoZ() const { return m_UpstreamTrackerOnlyRecoZ; }

    int m_UpstreamTrackerOnlyMCZ;
    void set_UpstreamTrackerOnlyMCZ(int UpstreamTrackerOnlyMCZ) { m_UpstreamTrackerOnlyMCZ = UpstreamTrackerOnlyMCZ; }
    int get_UpstreamTrackerOnlyMCZ() const { return m_UpstreamTrackerOnlyMCZ; }
    
    float m_LHR_score;
    void set_LHR_score(float LHR_score) { m_LHR_score = LHR_score; }
    float get_LHR_score() const { return m_LHR_score; }

    int m_LHR_valid;
    void set_LHR_valid(int LHR_valid) { m_LHR_valid = LHR_valid; }
    int get_LHR_valid() const { return m_LHR_valid; }
    
    float m_trk_mom_entrance;
    void set_trk_mom_entrance(float trk_mom_entrance) { m_trk_mom_entrance = trk_mom_entrance; }
    float get_trk_mom_entrance() const { return m_trk_mom_entrance; }

    float m_trk_mom_center;
    void set_trk_mom_center(float trk_mom_center) { m_trk_mom_center = trk_mom_center; }
    float get_trk_mom_center() const { return m_trk_mom_center; }

    float m_trk_mom_exit;
    void set_trk_mom_exit(float trk_mom_exit) { m_trk_mom_exit = trk_mom_exit; }
    float get_trk_mom_exit() const { return m_trk_mom_exit; }
    
    float m_mc_mom_entrance;
    void set_mc_mom_entrance(float mc_mom_entrance) { m_mc_mom_entrance = mc_mom_entrance; }
    float get_mc_mom_entrance() const { return m_mc_mom_entrance; }


    float m_mc_mom_exit;
    void set_mc_mom_exit(float mc_mom_exit) { m_mc_mom_exit = mc_mom_exit; }
    float get_mc_mom_exit() const { return m_mc_mom_exit; }

    
    float m_plane_primary_x;
    void set_plane_primary_x(float plane_primary_x) { m_plane_primary_x = plane_primary_x;}
    float get_plane_primary_x() const { return m_plane_primary_x; }

    float m_plane_primary_y;
    void set_plane_primary_y(float plane_primary_y) { m_plane_primary_y = plane_primary_y;}
    float get_plane_primary_y() const	{ return m_plane_primary_y; }

    float m_plane_primary_z;
    void set_plane_primary_z(float plane_primary_z) { m_plane_primary_z = plane_primary_z;}
    float get_plane_primary_z() const	{ return m_plane_primary_z; }

    
    float m_plane_pos_x;
    void set_plane_pos_x(float plane_pos_x) { m_plane_pos_x = plane_pos_x;}
    float get_plane_pos_x() const { return m_plane_pos_x; }

    float m_plane_pos_y;
    void set_plane_pos_y(float plane_pos_y) { m_plane_pos_y = plane_pos_y;}
    float get_plane_pos_y() const { return m_plane_pos_y; }

    float m_plane_pos_z;
    void set_plane_pos_z(float plane_pos_z) { m_plane_pos_z = plane_pos_z;}
    float get_plane_pos_z() const { return m_plane_pos_z; }

    float m_t0err;
    void set_t0err(float t0err) { m_t0err = t0err;}
    float get_t0err() const { return m_t0err;}
    
    float m_lh_t0err;
    void set_lh_t0err(float lh_t0err) { m_lh_t0err = lh_t0err;}
    float get_lh_t0err() const { return m_lh_t0err;}
    

    float m_trk_fitcon;
    void set_trk_fitcon(float trk_fitcon) { m_trk_fitcon = trk_fitcon;}
    float get_trk_fitcon() const { return m_trk_fitcon;}

    
    
    std::vector<int> m_trk_nmatactive;
    void set_trk_nmatactive(std::vector<int> trk_nmatactive) { m_trk_nmatactive = trk_nmatactive;}
    std::vector<int> get_trk_nmatactive() const { return m_trk_nmatactive; }

    std::vector<int> m_trk_nnullambig;
    void set_trk_nnullambig(std::vector<int> trk_nnullambig) { m_trk_nnullambig = trk_nnullambig;}
    std::vector<int> get_trk_nnullambig() const { return m_trk_nnullambig; }

    std::vector<int> m_nhits;
    void set_nhits(std::vector<int> trk_nhits) { m_nhits = trk_nhits;}
    std::vector<int> get_nhits() const { return m_nhits; }
    
    float m_sim_parent_x;
    void set_sim_parent_x(float sim_parent_x) { m_sim_parent_x = sim_parent_x;}
    float get_sim_parent_x() const { return m_sim_parent_x; }

    float m_sim_parent_y;
    void set_sim_parent_y(float sim_parent_y) { m_sim_parent_y = sim_parent_y;}
    float get_sim_parent_y() const { return m_sim_parent_y; }

    float m_sim_parent_z;
    void set_sim_parent_z(float sim_parent_z) { m_sim_parent_z = sim_parent_z;}
    float get_sim_parent_z() const { return m_sim_parent_z; }

    float m_sim_parent_mom_x;
    void set_sim_parent_mom_x(float sim_parent_mom_x) { m_sim_parent_mom_x = sim_parent_mom_x;}
    float get_sim_parent_mom_x() const { return m_sim_parent_mom_x; }

    float m_sim_parent_mom_y;
    void set_sim_parent_mom_y(float sim_parent_mom_y) { m_sim_parent_mom_y = sim_parent_mom_y;}
    float get_sim_parent_mom_y() const { return m_sim_parent_mom_y; }

    float m_sim_parent_mom_z;
    void set_sim_parent_mom_z(float sim_parent_mom_z) { m_sim_parent_mom_z = sim_parent_mom_z;}
    float get_sim_parent_mom_z() const { return m_sim_parent_mom_z; }
    
    std::vector<mu2e::CrvHitInfoReco> m_CrvHitInfoReco;
    void set_CrvHitInfoReco(std::vector<mu2e::CrvHitInfoReco> CrvHitInfoReco) { m_CrvHitInfoReco = CrvHitInfoReco;};
    std::vector<mu2e::CrvHitInfoReco> get_CrvHitInfoReco() const { return m_CrvHitInfoReco; }

    //set_CrvHitInfoMC
    std::vector<mu2e::CrvHitInfoMC> m_CrvHitInfoMC;
    void set_CrvHitInfoMC(std::vector<mu2e::CrvHitInfoMC> CrvHitInfoMC) { m_CrvHitInfoMC = CrvHitInfoMC;};
    std::vector<mu2e::CrvHitInfoMC> get_CrvHitInfoMC() const { return m_CrvHitInfoMC; }

    int m_trk_status;
    void set_trk_status(int trk_status) { m_trk_status = trk_status; }
    int get_trk_status() const { return m_trk_status; }
    
    
    int m_status;
    void set_status(int status) { m_status = status; }
    int get_status() const { return m_status; }

    int m_sector_number;
    void set_sector_number(int sector_number) { m_sector_number = sector_number; }
    int get_sector_number() const { return m_sector_number; }
    
    // event info
    int m_trkpid;
    void set_trkpid(int trkpid) { m_trkpid = trkpid; }
    int get_trkpid() const { return m_trkpid; }


    float m_trkpid_score;
    void set_trkpid_score(float trkpid_score) { m_trkpid_score = trkpid_score; }
    float get_trkpid_score() const { return m_trkpid_score; }
    
    int m_event_num = -1;
    void set_event_num(int event_num) { m_event_num = event_num; }
    int get_event_num() const { return m_event_num; }

    int m_event_subrun = -1;
    void set_event_subrun(int event_subrun) { m_event_subrun = event_subrun; }
    int get_event_subrun() const { return m_event_subrun; }

    // need to check nactive at entrance, middle, and end
    std::vector<int> m_nactive = {};
    void set_nactive(std::vector<int> nactive) { m_nactive = nactive; }
    std::vector<int> get_nactive() const { return m_nactive; }

    int m_nactive0 = {};
    void set_nactive0(int nactive0) { m_nactive0 = nactive0; }
    int get_nactive0() const { return m_nactive0; }

    int m_nmatactive0 = {};
    void set_trk_nmatactive0(int nmatactive0) { m_nmatactive0 = nmatactive0; }
    int get_trk_nmatactive0() const { return m_nmatactive0; }

    int m_nhits0 = {};
    void set_nhits0(int nhits0) { m_nhits0 = nhits0; }
    int get_nhits0() const { return m_nhits0; }

    int m_nnullambig0 = {};
    void set_trk_nnullambig0(int nnullambig0) { m_nnullambig0 = nnullambig0; }
    int get_trk_nnullambig0() const { return m_nnullambig0; }
    
    int m_hit_count = -9999;
    void set_hit_count(int hit_count) { m_hit_count = hit_count; }
    int get_hit_count() const { return m_hit_count; }
    
    int m_upstream = -1;
    void set_upstream(int upstream) { m_upstream = upstream; }
    int get_upstream() const { return m_upstream; }


    int m_upstream_veto = -1;
    void set_upstream_veto(int upstream_veto) { m_upstream_veto = upstream_veto; }
    int get_upstream_veto() const { return m_upstream_veto; }
    
    // siminfo
    int m_sim_matched_hits = -1;
    int m_sim_active_matched_hits = -1;
    int m_sim_rank = -1;
    int m_sim_pdg_parent = -1;
    int m_sim_pdg_child = -1;
    int m_sim_startCode = -1;
    int m_sim_stopCode = -1;
    int m_sim_gen = -1;
    float m_sim_time = -1.0;
    float m_sim_pdg_parent_mom = -9999;
    
    XYZVectorF m_sim_mom = XYZVectorF();  // origin momentumof the SimParticle [MeV/c]
    XYZVectorF m_sim_pos = XYZVectorF();  // origin position of the SimParticle [mm, in detector coords]
    XYZVectorF m_sim_endmom = XYZVectorF();  // end momentumof the SimParticle [MeV/c]
    XYZVectorF m_sim_endpos = XYZVectorF();  // end position of the SimParticle [mm, in detector coords]

    XYZVectorF m_pdg_sim_mom = XYZVectorF();  // origin momentumof the SimParticle [MeV/c]                                     
    XYZVectorF m_pdg_sim_pos = XYZVectorF();  // origin position of the SimParticle [mm, in detector coords]                   
    XYZVectorF m_pdg_sim_endmom = XYZVectorF();  // end momentumof the SimParticle [MeV/c]                                     
    XYZVectorF m_pdg_sim_endpos = XYZVectorF();  // end position of the SimParticle [mm, in detector coords]
    
    void set_sim_matched_hits(int sim_matched_hits) { m_sim_matched_hits = sim_matched_hits; }
    void set_sim_active_matched_hits(int sim_active_matched_hits) { m_sim_active_matched_hits = sim_active_matched_hits; }
    void set_sim_rank(int sim_rank) { m_sim_rank = sim_rank; }
    void set_sim_pdg_parent(int sim_pdg_parent) { m_sim_pdg_parent = sim_pdg_parent; }
    void set_sim_pdg_child(int sim_pdg_child) { m_sim_pdg_child = sim_pdg_child; }
    void set_sim_startCode(int sim_startCode) { m_sim_startCode = sim_startCode; }
    void set_sim_stopCode(int sim_stopCode) { m_sim_stopCode = sim_stopCode; }
    void set_sim_gen(int sim_gen) { m_sim_gen = sim_gen; }
    void set_sim_time(int sim_time) { m_sim_time = sim_time; }
    void set_sim_mom(XYZVectorF sim_mom) { m_sim_mom = sim_mom; }
    void set_sim_pos(XYZVectorF sim_pos) { m_sim_pos = sim_pos; }
    void set_sim_endmom(XYZVectorF sim_endmom) { m_sim_endmom = sim_endmom; }
    void set_sim_endpos(XYZVectorF sim_endpos) { m_sim_endpos = sim_endpos; }

    void set_pdg_sim_mom(XYZVectorF pdg_sim_mom) { m_pdg_sim_mom = pdg_sim_mom; }
    void set_pdg_sim_pos(XYZVectorF pdg_sim_pos) { m_pdg_sim_pos = pdg_sim_pos; }
    void set_pdg_sim_endmom(XYZVectorF pdg_sim_endmom) { m_pdg_sim_endmom = pdg_sim_endmom; }
    void set_pdg_sim_endpos(XYZVectorF pdg_sim_endpos) { m_pdg_sim_endpos = pdg_sim_endpos; }
    

    void set_sim_pdg_parent_mom(float sim_pdg_parent_mom) { m_sim_pdg_parent_mom = sim_pdg_parent_mom; }
    
    int get_sim_matched_hits() const { return m_sim_matched_hits; }
    int get_sim_active_matched_hits() const { return m_sim_active_matched_hits; }
    int get_sim_rank() const { return m_sim_rank; }
    int get_sim_pdg_parent() const { return m_sim_pdg_parent; }
    int get_sim_pdg_child() const { return m_sim_pdg_child; }
    int get_sim_startCode() const { return m_sim_startCode; }
    int get_sim_stopCode() const { return m_sim_stopCode; }
    int get_sim_gen() const { return m_sim_gen; }
    int get_sim_time() const { return m_sim_time; }
    XYZVectorF get_sim_mom() const { return m_sim_mom; }
    XYZVectorF get_sim_pos() const { return m_sim_pos; }
    XYZVectorF get_sim_endmom() const { return m_sim_endmom; }
    XYZVectorF get_sim_endpos() const { return m_sim_endpos; }

    XYZVectorF get_pdg_sim_mom() const { return m_pdg_sim_mom; }
    XYZVectorF get_pdg_sim_pos() const { return m_pdg_sim_pos; }
    XYZVectorF get_pdg_sim_endmom() const { return m_pdg_sim_endmom; }
    XYZVectorF get_pdg_sim_endpos() const { return m_pdg_sim_endpos; }

    float get_sim_pdg_parent_mom() const { return m_sim_pdg_parent_mom; }


    int m_trk_pdg;
    void set_trk_pdg(int trk_pdg) { m_trk_pdg = trk_pdg; }
    int get_trk_pdg() const { return m_trk_pdg; }

    
    // trkfit info
    XYZVectorF m_trkfit_mom;
    XYZVectorF m_trkfit_pos;
    float m_trkfit_time;
    float m_trkfit_momerr = -1000;  // projected error on the scalar momentum
    bool m_trkfit_inbounds = false; // was the intersection within the (literal) surface bounds
    bool m_trkfit_gap = false; // was the intersection in a piecewise trajectory gap
    bool m_trkfit_early = false; // is this the earliest intersection for this track
    bool m_trkfit_late = false; // is this the latest intersection for this track
    int m_trkfit_sid = SurfaceIdEnum::unknown; // SurfaceId of the intersected surface, see Offline/KinKalGeom/inc/SurfaceId.hh
    int m_trkfit_sindex = 0; // index to the intersected surface (for multi-surface elements like StoppingTarget)
    float m_trkfit_entrance_x = -9999;
    float m_trkfit_entrance_y = -9999;
    float m_trkfit_entrance_z = -9999;
    
    void set_trkfit_mom(XYZVectorF trkfit_mom) { m_trkfit_mom = trkfit_mom; }
    void set_trkfit_pos(XYZVectorF trkfit_pos) { m_trkfit_pos = trkfit_pos; }
    void set_trkfit_time(float trkfit_time) { m_trkfit_time = trkfit_time; }
    void set_trkfit_momerr(float trkfit_momerr) { m_trkfit_momerr = trkfit_momerr;}
    void set_trkfit_inbounds(bool trkfit_inbounds) { m_trkfit_inbounds = trkfit_inbounds; }
    void set_trkfit_gap(bool trkfit_gap) { m_trkfit_gap = trkfit_gap; }
    void set_trkfit_early(bool trkfit_early) { m_trkfit_early = trkfit_early; }
    void set_trkfit_late(bool trkfit_late) { m_trkfit_late = trkfit_late; }
    void set_trkfit_sid(int trkfit_sid) { m_trkfit_sid = trkfit_sid; }
    void set_trkfit_sindex(int trkfit_sindex) { m_trkfit_sindex = trkfit_sindex; }
    void set_trkfit_entrance_x(float trkfit_entrance_x) { m_trkfit_entrance_x = trkfit_entrance_x;}
    void set_trkfit_entrance_y(float trkfit_entrance_y) { m_trkfit_entrance_y = trkfit_entrance_y;}
    void set_trkfit_entrance_z(float trkfit_entrance_z) { m_trkfit_entrance_z = trkfit_entrance_z;}
    
    XYZVectorF get_trkfit_mom() const { return m_trkfit_mom; }
    XYZVectorF get_trkfit_pos() const { return m_trkfit_pos; }
    double get_trkfit_time() const { return m_trkfit_time; }
    float get_trkfit_momerr() const { return m_trkfit_momerr; }
    bool get_trkfit_inbounds() const { return m_trkfit_inbounds; }
    bool get_trkfit_gap() const { return m_trkfit_gap; }
    bool get_trkfit_early() const { return m_trkfit_early; }
    bool get_trkfit_late() const { return m_trkfit_late; }
    int get_trkfit_side() const { return m_trkfit_sid; }
    int get_trkfit_sindex() const { return m_trkfit_sindex; }
    float get_trkfit_entrance_x() const { return m_trkfit_entrance_x; }
    float get_trkfit_entrance_y() const { return m_trkfit_entrance_y; }
    float get_trkfit_entrance_z() const { return m_trkfit_entrance_z; }
    
    // trkqual
    float m_trkqual = -1;

    void set_trkqual(float trkqual) { m_trkqual = trkqual; }
    float get_trkqual() const { return m_trkqual; }
    
    // loop helix
    float m_loophelix_maxr = 0;
    float m_loophelix_rad=0,m_loophelix_lam=0,m_loophelix_cx=0,m_loophelix_cy=0,m_loophelix_phi0=0,m_loophelix_t0=0,m_loophelix_d0=0,m_loophelix_tanDip=0;
    float m_loophelix_raderr=0,m_loophelix_lamerr=0,m_loophelix_cxerr=0,m_loophelix_cyerr=0,m_loophelix_phi0err=0,m_loophelix_t0err=0;

    void set_loophelix_maxr(float loophelix_maxr) { m_loophelix_maxr = loophelix_maxr; }
    void set_loophelix_rad(float loophelix_rad) { m_loophelix_rad = loophelix_rad; }
    void set_loophelix_lam(float loophelix_lam) { m_loophelix_lam = loophelix_lam; }
    void set_loophelix_cx(float loophelix_cx) { m_loophelix_cx = loophelix_cx; }
    void set_loophelix_cy(float loophelix_cy) { m_loophelix_cy = loophelix_cy; }
    void set_loophelix_phi0(float loophelix_phi0) { m_loophelix_phi0 = loophelix_phi0; }
    void set_loophelix_t0(float loophelix_t0) { m_loophelix_t0 = loophelix_t0; }
    void set_loophelix_d0(float loophelix_d0) { m_loophelix_d0 = loophelix_d0; }
    void set_loophelix_tanDip(float loophelix_tanDip) { m_loophelix_tanDip = loophelix_tanDip; }
    void set_loophelix_raderr(float loophelix_raderr) { m_loophelix_raderr = loophelix_raderr; }
    void set_loophelix_lamerr(float loophelix_lamerr) { m_loophelix_lamerr = loophelix_lamerr; }
    void set_loophelix_cxerr(float loophelix_cxerr) { m_loophelix_cxerr = loophelix_cxerr; }
    void set_loophelix_cyerr(float loophelix_cyerr) { m_loophelix_cyerr = loophelix_cyerr; }
    void set_loophelix_phi0err(float loophelix_phi0err) { m_loophelix_phi0err = loophelix_phi0err; }
    void set_loophelix_t0err(float loophelix_t0err) { m_loophelix_t0err = loophelix_t0err; }

    float get_loophelix_maxr() const { return m_loophelix_maxr; }
    float get_loophelix_rad() const { return m_loophelix_rad; }
    float get_loophelix_lam() const { return m_loophelix_lam; }
    float get_loophelix_cx() const { return m_loophelix_cx; }
    float get_loophelix_cy() const { return m_loophelix_cy; }
    float get_loophelix_phi0() const { return m_loophelix_phi0; }
    float get_loophelix_t0() const { return m_loophelix_t0; }
    float get_loophelix_d0() const { return m_loophelix_d0; }
    float get_loophelix_tanDip() const { return m_loophelix_tanDip; }
    float get_loophelix_raderr() const { return m_loophelix_raderr; }
    float get_loophelix_lamerr() const { return m_loophelix_lamerr; }
    float get_loophelix_cxerr() const { return m_loophelix_cxerr; }
    float get_loophelix_cyerr() const { return m_loophelix_cyerr; }	
    float get_loophelix_phi0err() const { return	m_loophelix_phi0err; }
    float get_loophelix_t0err() const { return m_loophelix_t0err; }

    // crv

    mu2e::CrvHitInfoReco m_trigger_crvcoinc;
    void set_trigger_crvcoinc(mu2e::CrvHitInfoReco trigger_crvcoinc) { m_trigger_crvcoinc = trigger_crvcoinc; }
    mu2e::CrvHitInfoReco get_trigger_crvcoinc() const { return m_trigger_crvcoinc; } 
    
    std::vector<float> m_crvcoinc_time = {};
    void set_crvcoinc_time(std::vector<float> crvcoinc_time) { m_crvcoinc_time = crvcoinc_time; }
    std::vector<float> get_crvcoinc_time() const { return m_crvcoinc_time; }

    std::vector<float> m_crvcoinc_PEs = {};
    void set_crvcoinc_PEs(std::vector<float> crvcoinc_PEs) { m_crvcoinc_PEs = crvcoinc_PEs; }
    std::vector<float> get_crvcoinc_PEs() const { return m_crvcoinc_PEs; }
    
    std::vector<float> m_crvcoinc_PEs_per_layer = {};
    void set_crvcoinc_PEs_per_layer(std::vector<float> crvcoinc_PEs_per_layer) { m_crvcoinc_PEs_per_layer = crvcoinc_PEs_per_layer; }
    std::vector<float> get_crvcoinc_PEs_per_layer() const { return m_crvcoinc_PEs_per_layer; }

    float m_crv_threshold = -1;
    void set_crv_threshold(float crv_threshold) { m_crv_threshold = crv_threshold; }
    float get_crv_threshold() const { return m_crv_threshold; }

    
    int m_crv_pass = -1;
    void set_crv_pass(int crv_pass) { m_crv_pass = crv_pass; }
    int get_crv_pass() const { return m_crv_pass; }

    bool m_passCRV = false;
    void set_passCRV(bool passCRV) { m_passCRV = passCRV; }
    bool get_passCRV() const { return m_passCRV; }
    
    
    // calo
    float m_calo_dt = -999;
    void set_calo_dt(float calo_dt) { m_calo_dt = calo_dt; }
    float get_calo_dt() const { return m_calo_dt; }
    
    float m_calo_E = -999;
    void set_calo_E(float calo_E) { m_calo_E = calo_E; }
    float get_calo_E() const { return m_calo_E; }

    float m_calo_dt_muon = -999;
    void set_calo_dt_muon(float calo_dt_muon) { m_calo_dt_muon = calo_dt_muon; }
    float get_calo_dt_muon() const { return m_calo_dt_muon; }

    float m_calo_E_muon = -999;
    void set_calo_E_muon(float calo_E_muon) { m_calo_E_muon = calo_E_muon; }
    float get_calo_E_muon() const { return m_calo_E_muon; }

    
  };

}

#endif
