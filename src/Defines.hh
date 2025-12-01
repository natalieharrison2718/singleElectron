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

std::vector<mu2e::TrackEvent> makeTrackEvent(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, std::vector<std::vector<mu2e::SurfaceStepInfo>> trksegsmc,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nhits, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, ROOT::VecOps::RVec<Int_t> trk_status, int event_num, int event_run, int event_subrun, ROOT::VecOps::RVec<Int_t> track_pdg, int sectorNumber, ROOT::VecOps::RVec<Float_t> track_fitcon, ROOT::VecOps::RVec<Int_t> track_nmatactive, ROOT::VecOps::RVec<Int_t> track_nnullambig,ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt);


std::vector<mu2e::TrackEvent> printSimInfo(std::vector<std::vector<mu2e::SimInfo>> simInfo, int eventnum, int event_subrun);

//std::vector<float> convertRVecFloatToVector(ROOT::VecOps::RVec<Float_t> rvec);
//std::vector<int> convertRVecIntToVector(ROOT::VecOps::RVec<Int_t> rvec);

std::vector<mu2e::TrackEvent> tracks_pass_upstream(std::vector<mu2e::TrackEvent> trackEvents);
std::vector<mu2e::TrackEvent> tracks_pass_trkpid(std::vector<mu2e::TrackEvent> trackEvents, int requested_trkpid, float trkpid_cut);
std::vector<mu2e::TrackEvent> tracks_status_trkpid(std::vector<mu2e::TrackEvent> trackEvents, int requested_trkpid);




#endif // DEFINES_H
