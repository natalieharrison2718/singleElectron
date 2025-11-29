#include <vector>
#ifdef __CINT__
#pragma link off all globals;
#pragma link off all classes;
#pragma link off all functions;

#pragma link C++ namespace mu2e;
#pragma link C++ namespace ROOT::VecOps;

// Need these lines despite errors like "Unused class rule: ROOT::VecOps::RVec<vector<mu2e::SimInfo>>"
// will seg fault otherwise
#pragma link C++ class mu2e::TrkInfo+ ;
#pragma link C++ class mu2e::TrkSegInfo+ ;
#pragma link C++ class mu2e::TrkInfoMC+ ;
#pragma link C++ class mu2e::MCRelationship+ ;
#pragma link C++ class mu2e::LoopHelixInfo+ ;
#pragma link C++ class mu2e::SimInfo+ ;
#pragma link C++ class mu2e::Event+ ;
#pragma link C++ class mu2e::TrackEvent+ ;
#pragma link C++ class mu2e::HelixInfo+;
#pragma link C++ class mu2e::CrvHitInfoReco+;
#pragma link C++ class mu2e::CrvHitInfoMC+;
#pragma link C++ class mu2e::SurfaceStepInfo+;
#pragma link C++ class vector<vector<mu2e::TrkSegInfo>>+ ;
#pragma link C++ class vector<vector<mu2e::LoopHelixInfo>>+ ;
#pragma link C++ class vector<vector<mu2e::HelixInfo>>+ ;
#pragma link C++ class vector<vector<mu2e::SimInfo>>+ ;
#pragma link C++ class vector<vector<mu2e::SurfaceStepInfo>>+ ;
#pragma link C++ class vector<mu2e::TrkSegInfo>+ ;
#pragma link C++ class vector<mu2e::CrvHitInfoReco>*+ ;
#pragma link C++ class vector<mu2e::CrvHitInfoMC>*+ ;
#pragma link C++ class vector<mu2e::CrvHitInfoReco>+ ;
#pragma link C++ class vector<mu2e::CrvHitInfoMC>+ ;
#pragma link C++ class vector<mu2e::LoopHelixInfo>+ ;
#pragma link C++ class vector<mu2e::HelixInfo>+ ;
#pragma link C++ class vector<mu2e::SimInfo>+ ;
#pragma link C++ class vector<mu2e::TrackEvent>+ ;
#pragma link C++ class ROOT::VecOps::RVec<vector<mu2e::SimInfo>>;
#pragma link C++ class ROOT::VecOps::RVec<Int_t>+ ;
#pragma	link C++ class ROOT::VecOps::RVec<Float_t>+ ;
#pragma link C++ class ROOT::VecOps::RVec<mu2e::CrvHitInfoReco>+ ;

#endif
