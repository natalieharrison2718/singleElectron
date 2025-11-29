#ifndef DEFINES_HH
#define DEFINES_HH


#include <vector>
#include <TLorentzVector.h>
#include <ROOT/RVec.hxx>
//#include "Event_v2.hh"
#include "MCRelationship.hh"
//#include "mu2e_namespace.hh"
#include "TBranch.h"
#include "RootVectors.hh"
#include "TrackEvent.hh"

using namespace mu2e;

mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy);
mu2e::SimInfo findTrackParent(std::vector<mu2e::SimInfo> genealogy, bool debug);
int findTrackParentIndex(std::vector<mu2e::SimInfo> genealogy);

std::vector<mu2e::TrackEvent> makeEvent(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, std::vector<std::vector<mu2e::SurfaceStepInfo>> trksegsmc,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nhits, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, ROOT::VecOps::RVec<Int_t> trk_status, int event_num, int event_run, int event_subrun, std::vector<mu2e::CrvHitInfoReco> crvcoincs,std::vector<mu2e::CrvHitInfoMC> crvcoincsmc, ROOT::VecOps::RVec<Int_t> track_pdg, int sectorNumber, ROOT::VecOps::RVec<Float_t> track_fitcon, ROOT::VecOps::RVec<Int_t> track_nmatactive, ROOT::VecOps::RVec<Int_t> track_nnullambig,ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt, TH1F *truth_muon_dt_prob, TH1F *truth_muon_E_over_p_prob, TH1F *truth_electron_dt_prob, TH1F *truth_electron_E_over_p_prob, float LHR_cutoff);


std::vector<mu2e::TrackEvent> makeEvent_Plane(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, std::vector<std::vector<mu2e::SurfaceStepInfo>> trksegsmc,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nhits, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, ROOT::VecOps::RVec<Int_t> trk_status, int event_num, int event_run, int event_subrun, std::vector<mu2e::CrvHitInfoReco> crvcoincs,std::vector<mu2e::CrvHitInfoMC> crvcoincsmc, ROOT::VecOps::RVec<Int_t> track_pdg, int sectorNumber, ROOT::VecOps::RVec<Float_t> track_fitcon, ROOT::VecOps::RVec<Int_t> track_nmatactive, ROOT::VecOps::RVec<Int_t> track_nnullambig,ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt, TH1F *truth_muon_dt_prob, TH1F *truth_muon_E_over_p_prob, TH1F *truth_electron_dt_prob, TH1F *truth_electron_E_over_p_prob, float LHR_cutoff,ROOT::VecOps::RVec<Float_t> plane_primary_x, ROOT::VecOps::RVec<Float_t> plane_primary_y, ROOT::VecOps::RVec<Float_t> plane_primary_z, ROOT::VecOps::RVec<Float_t> plane_pos_x, ROOT::VecOps::RVec<Float_t> plane_pos_y, ROOT::VecOps::RVec<Float_t> plane_pos_z);

std::vector<mu2e::TrackEvent> makeEventTruthPDG(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, std::vector<std::vector<mu2e::SurfaceStepInfo>> trksegsmc,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nhits, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, ROOT::VecOps::RVec<Int_t> trk_status, int event_num, int event_run, int event_subrun, std::vector<mu2e::CrvHitInfoReco> crvcoincs,std::vector<mu2e::CrvHitInfoMC> crvcoincsmc, ROOT::VecOps::RVec<Int_t> track_pdg, int sectorNumber, ROOT::VecOps::RVec<Float_t> track_fitcon, ROOT::VecOps::RVec<Int_t> track_nmatactive, ROOT::VecOps::RVec<Int_t> track_nnullambig,ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt);


std::vector<mu2e::TrackEvent> makeEventTruthPDG_Plane(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, std::vector<std::vector<mu2e::SurfaceStepInfo>> trksegsmc,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nhits, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, ROOT::VecOps::RVec<Int_t> trk_status, int event_num, int event_run, int event_subrun, std::vector<mu2e::CrvHitInfoReco> crvcoincs,std::vector<mu2e::CrvHitInfoMC> crvcoincsmc, ROOT::VecOps::RVec<Int_t> track_pdg, int sectorNumber, ROOT::VecOps::RVec<Float_t> track_fitcon, ROOT::VecOps::RVec<Int_t> track_nmatactive, ROOT::VecOps::RVec<Int_t> track_nnullambig,ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt,ROOT::VecOps::RVec<float> plane_primary_x, ROOT::VecOps::RVec<float> plane_primary_y, ROOT::VecOps::RVec<float> plane_primary_z, ROOT::VecOps::RVec<float> plane_pos_x, ROOT::VecOps::RVec<float> plane_pos_y, ROOT::VecOps::RVec<float> plane_pos_z);


std::vector<mu2e::TrackEvent> makeEventTrackPID(std::vector<std::vector<mu2e::SimInfo>> trkmcsim,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, int event_num, int event_run, int event_subrun, std::vector<mu2e::CrvHitInfoReco> crvcoincs,std::vector<mu2e::CrvHitInfoMC> crvcoincsmc, ROOT::VecOps::RVec<Int_t> track_pdg, ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt, int requested_trkpid);

std::vector<mu2e::TrackEvent> printSimInfo(std::vector<std::vector<mu2e::SimInfo>> simInfo, int eventnum, int event_subrun);

//std::vector<float> convertRVecFloatToVector(ROOT::VecOps::RVec<Float_t> rvec);
//std::vector<int> convertRVecIntToVector(ROOT::VecOps::RVec<Int_t> rvec);
bool passCRV(float trkfit_time, std::vector<float> crvcoinc_time);

bool upstream(std::vector<std::vector<mu2e::TrkSegInfo>> trkFitInfo);

std::vector<mu2e::TrackEvent> tracks_pass_upstream(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_pass_nactive(std::vector<mu2e::TrackEvent> trackEvents, float nactive_cut);
std::vector<mu2e::TrackEvent> tracks_pass_demfit_t0(std::vector<mu2e::TrackEvent> trackEvents, float demfit_t0_min_cut, float demfit_t0_max_cut);
std::vector<mu2e::TrackEvent> tracks_pass_lh_maxr(std::vector<mu2e::TrackEvent> trackEvents, float lh_maxr_min_cut, float lh_maxr_max_cut);
std::vector<mu2e::TrackEvent> tracks_pass_momR(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_pass_signal_momR(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_pass_d0(std::vector<mu2e::TrackEvent> trackEvents, float d0_cut);
std::vector<mu2e::TrackEvent> tracks_pass_tandip(std::vector<mu2e::TrackEvent> trackEvents, float tandip_min_cut, float tandip_max_cut);
std::vector<mu2e::TrackEvent> tracks_pass_trkqual(std::vector<mu2e::TrackEvent> trackEvents, float trkqual_cut);
std::vector<mu2e::TrackEvent> tracks_pass_trkpid(std::vector<mu2e::TrackEvent> trackEvents, int requested_trkpid, float trkpid_cut);
std::vector<mu2e::TrackEvent> tracks_pass_crv(std::vector<mu2e::TrackEvent> trackEvents);

std::vector<mu2e::TrackEvent> tracks_pass_calo_hit(std::vector<mu2e::TrackEvent> trackEvents);

std::vector<mu2e::TrackEvent> tracks_status_nactive(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_status_demfit_t0(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_status_lh_maxr(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_status_momR(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_status_signal_momR(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_status_d0(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_status_tandip(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_status_trkqual(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_status_trkpid(std::vector<mu2e::TrackEvent> trackEvents, int requested_trkpid);
std::vector<mu2e::TrackEvent> tracks_status_crv(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_good_runSubrun(std::vector<mu2e::TrackEvent> trackEvents, std::vector<int> event_num, std::vector<int> event_subrun);
std::vector<mu2e::TrackEvent> tracks_bad_runSubrun(std::vector<mu2e::TrackEvent> trackEvents, std::vector<int> event_num, std::vector<int> event_subrun);
std::vector<mu2e::TrackEvent> pass_event_track_parent(std::vector<mu2e::TrackEvent> trackEvents, int requested_pdg);
std::vector<mu2e::TrackEvent> is_electron_track_fit(std::vector<mu2e::TrackEvent> trackEvents);



#endif // DEFINES_H
