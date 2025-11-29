#include "Defines.hh"
#include <vector>
#include "TBranch.h"
#include "TH1F.h"
#include <iostream>
#include <fstream>
#include "TMath.h"
#include <cassert>
#include <iostream>
#include <cmath>
#include <limits>
#include <TF1.h>
#include <fstream>
using namespace std;



// Helper function to print out vector size and contents for debugging
template <typename T>
void debugPrintVectorVec(const std::vector<T>& vec, const std::string& name) {
    std::cout << "DEBUG: vector '" << name << "' size = " << vec.size() << std::endl;
}

void debugPrintVectorFloat(ROOT::VecOps::RVec<Float_t> vec, const std::string& name) {
    std::cout << "DEBUG: vector '" << name << "' size = " << vec.size() << std::endl;
}

void debugPrintVectorInt(ROOT::VecOps::RVec<Int_t> vec, const std::string& name) {
    std::cout << "DEBUG: vector '" << name << "' size = " << vec.size() << std::endl;
}




std::vector<mu2e::TrackEvent> makeEvent(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, std::vector<std::vector<mu2e::SurfaceStepInfo>> trksegsmc,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nhits, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, ROOT::VecOps::RVec<Int_t> trk_status, int event_num, int event_run, int event_subrun, std::vector<mu2e::CrvHitInfoReco> crvcoincs,std::vector<mu2e::CrvHitInfoMC> crvcoincsmc, ROOT::VecOps::RVec<Int_t> track_pdg, int sectorNumber, ROOT::VecOps::RVec<Float_t> track_fitcon, ROOT::VecOps::RVec<Int_t> track_nmatactive, ROOT::VecOps::RVec<Int_t> track_nnullambig,ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt, TH1F *truth_muon_dt_prob, TH1F *truth_muon_E_over_p_prob, TH1F *truth_electron_dt_prob, TH1F *truth_electron_E_over_p_prob, float LHR_cutoff)
{
  
  gErrorIgnoreLevel = kError;
  
  std::vector<mu2e::TrackEvent> trackEvents;
  trackEvents.reserve(trkSegsInfo.size());
  
  bool same_size = true;
  
  if (trkmcsim.size() == trkSegsInfo.size() && trkmcsim.size() == loopHelixInfo.size())
    same_size = true;
  else
    return trackEvents;
  
  bool is_upstream = false;
  int num_eminus_track = 0;
  
  // for (int track = 0; track < trkSegsInfo.size(); track++)

  for (const auto& trkPDG : track_pdg)
    {
      
      /*
      // when iterating through 
      if (track_pdg.size() <= track) {
      continue;
      }
      */
      if (trkPDG == 11)
	{
	  num_eminus_track++;
	  is_upstream = true;
	}
    }

  // need track index
  for (int track = 0; track < trkSegsInfo.size(); track++)
    {
      
      // Debug all vector sizes before accessing                                           
      //debugPrintVectorInt(track_pdg, "track_pdg");                                         
      //debugPrintVectorVec(trksegsmc, "trksegsmc");                                         
      //debugPrintVectorVec(loopHelixInfo, "loopHelixInfo");
   
      // create object on the stack and push by value.
      mu2e::TrackEvent trackEvent;
      
      if (track_pdg.at(track) == 11) // e- fit
        {
	  
	  bool atEntrance = true;
          bool atCenter = true;
          bool atEnd = true;
	  
	  float t0err = 999;
          float t0err1 = 999;
          float t0err2 = 999;

	  float t0_0 = 999;
	  float t0_1 = 999;
	  float t0_2 = 999;

	  const std::vector<mu2e::TrkSegInfo>& trkSegInfo = trkSegsInfo.at(track);
	  const std::vector<mu2e::LoopHelixInfo>& loopHelicies = loopHelixInfo.at(track);
	  
          for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
            {
	      
              if (trkSegInfo.size() <= track_seg_num || loopHelixInfo.size() <= track_seg_num){
                std::cerr << "Vector size mismatch!" << std::endl;
                continue;
              }

	      const auto& trkSeg = trkSegInfo.at(track_seg_num);
	      const auto& loopHelix = loopHelicies.at(track_seg_num);

	      if (trkSeg.sid >= 0 && trkSeg.sid <3)
		{
                  if (trkSeg.mom.Z() < 0)
                    {
                      is_upstream = true;
                    }

                  if (trkSeg.sid == 0)
                    {
                      t0err1 = loopHelix.t0err;
                      atEntrance = true;
		      t0_0 = trkSeg.time;

                    }
                  else if (trkSeg.sid == 1)
                    {
                      t0err = loopHelix.t0err;
                      atCenter = true;
		      t0_1 = trkSeg.time;
                      trackEvent.set_hit_count(nhits.at(track));
                      trackEvent.set_trk_mom_center(trkSeg.mom.R());
                    }
		  else if (trkSeg.sid == 2)
                    {
                      t0err2 = loopHelix.t0err;
                      atEnd = true;
		      t0_2 = trkSeg.time;
                      trackEvent.set_trk_mom_exit(trkSeg.mom.R());
                    }
                }

	      
            }
	  
	  
          if (atEntrance == true && atCenter == true && atEnd == true)
	    {
	      
              for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
                {

                  // if any of the segments in the tracker points in -z direction, eliminate event. Returning an empty vector will do that.                           
                  // check quantites at first segment (entrance of tracker)
                  mu2e::SimInfo parent = findPrimaryParent(trkmcsim.at(track));
                  mu2e::SimInfo trackParent = findTrackParent(trkmcsim.at(track),false);

		  
		  
		  if (calo_dt.size() <= track || calo_edep.size() <= track)
		    {
		      std::cerr << "Vector size mismatch!" << std::endl;
		      continue;
		    }

		  const auto& trkSeg = trkSegInfo.at(track_seg_num);
		  const auto& loopHelix = loopHelicies.at(track_seg_num);

		  if (trkSeg.sid == 0)
		    {
		      // start by assuming track is muon.                                                                      
		      bool pass_trkpid = false;
		      
		      int trkpid; // the result of the algorithm, a result of an electron or a muon. Haven't resolved what to do if it is a pion.                                                                                                        
		      float trkpid_score; // the score that comes out of the log likelihood algorithm for Trk PID 
		      
		      if (calo_edep.at(track) / trkSeg.mom.R() > 0.00001)
			{
			  Int_t Prob_dT_bin = truth_muon_dt_prob->FindFixBin(calo_dt.at(track)); // was at(i)                  
			  float Prob_dT_mu = truth_muon_dt_prob->GetBinContent(Prob_dT_bin);
			  float Prob_dT_e = truth_electron_dt_prob->GetBinContent(Prob_dT_bin);
			  
			  Int_t Prob_E_over_p_bin = truth_muon_E_over_p_prob->FindFixBin(calo_edep.at(track)/trkSeg.mom.R());
			  float Prob_E_over_p_mu = truth_muon_E_over_p_prob->GetBinContent(Prob_E_over_p_bin);
			  float Prob_E_over_p_e = truth_electron_E_over_p_prob->GetBinContent(Prob_E_over_p_bin);
			  
			  float LHR = TMath::Log(Prob_dT_e) + TMath::Log(Prob_E_over_p_e) - TMath::Log(Prob_dT_mu) - TMath::Log(Prob_E_over_p_mu);
			  trkpid_score = LHR;
			  if (LHR >= LHR_cutoff)
			    pass_trkpid = true;
			  
			  if (pass_trkpid == true)
			    trkpid = 11;
			  else
			    trkpid = 13;
			}
		      
		      if (is_upstream == false)
			trackEvent.set_upstream(0);
		      else
			trackEvent.set_upstream(-1);
		      
		      trackEvent.set_calo_dt(calo_dt.at(track));
		      trackEvent.set_calo_E(calo_edep.at(track));
		      
		      trackEvent.set_trkpid(trkpid);
		      
		      trackEvent.set_event_num(event_num);
		      trackEvent.set_event_subrun(event_subrun);
		      trackEvent.set_trkqual(trkqual.at(track));
		      
		      trackEvent.set_CrvHitInfoReco(crvcoincs);
		      trackEvent.set_CrvHitInfoMC(crvcoincsmc);
		      
		      std::vector<int> nactive_vec(nactive.begin(),nactive.end());
		      
		      trackEvent.set_nactive(nactive_vec);
		      
		      trackEvent.set_sim_pdg_parent(parent.pdg);
		      trackEvent.set_sim_pdg_parent_mom(parent.mom.R());
		      trackEvent.set_sim_pdg_child(trackParent.pdg);
		      
		      trackEvent.set_sim_parent_x(parent.pos.X()); // note this is cosmic parent. should name method sim_pdg_parent_x
		      trackEvent.set_sim_parent_y(parent.pos.Y());
		      trackEvent.set_sim_parent_z(parent.pos.Z());
		      trackEvent.set_nactive0(nactive.at(track));
		      
		      trackEvent.set_trk_mom_entrance(trkSeg.mom.R());
		      trackEvent.set_trkfit_mom(trkSeg.mom);
		      trackEvent.set_trkfit_pos(trkSeg.pos);
		      trackEvent.set_trkfit_entrance_x(trkSeg.pos.X());
		      trackEvent.set_trkfit_entrance_y(trkSeg.pos.Y());
		      trackEvent.set_trkfit_entrance_z(trkSeg.pos.Z());
		      trackEvent.set_trkfit_time(t0_1);
		      trackEvent.set_trkfit_momerr(trkSeg.momerr);
		      
		      trackEvent.set_trkfit_sid(trkSeg.sid);
		      
		      trackEvent.set_loophelix_maxr(loopHelix.maxr);
		      trackEvent.set_loophelix_rad(loopHelix.rad);
		      trackEvent.set_loophelix_lam(loopHelix.lam);
		      trackEvent.set_loophelix_cx(loopHelix.cx);
		      trackEvent.set_loophelix_cy(loopHelix.cy);
		      trackEvent.set_loophelix_phi0(loopHelix.phi0);
		      trackEvent.set_loophelix_t0(loopHelix.t0);
		      trackEvent.set_t0err(t0err);
		      // d0_value = TMath::Sqrt(lh_cx*lh_cx + lh_cy*lh_cy) - TMath::Abs(lh_rad);
		      trackEvent.set_loophelix_d0(loopHelix.d0);
		      //trackEvent.set_loophelix_tanDip(loopHelixInfo.at(track).at(track_seg_num).tanDip);
		      trackEvent.set_loophelix_tanDip(trkSeg.mom.Z()/TMath::Sqrt(trkSeg.mom.X()*trkSeg.mom.X()+trkSeg.mom.Y()*trkSeg.mom.Y()));
		      trackEvent.set_loophelix_raderr(loopHelix.raderr);
		      trackEvent.set_loophelix_lamerr(loopHelix.lamerr);
		      trackEvent.set_loophelix_cxerr(loopHelix.cxerr);
		      trackEvent.set_loophelix_cyerr(loopHelix.cyerr);
		      trackEvent.set_loophelix_phi0err(loopHelix.phi0err);
		      trackEvent.set_loophelix_t0err(loopHelix.t0err);
		      
		      trackEvents.emplace_back(std::move(trackEvent));
		    }
		}
	      
	    }
	}
    }
  
  return trackEvents;
  
}

std::vector<mu2e::TrackEvent> makeEvent_Plane(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, std::vector<std::vector<mu2e::SurfaceStepInfo>> trksegsmc,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nhits, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, ROOT::VecOps::RVec<Int_t> trk_status, int event_num, int event_run, int event_subrun, std::vector<mu2e::CrvHitInfoReco> crvcoincs,std::vector<mu2e::CrvHitInfoMC> crvcoincsmc, ROOT::VecOps::RVec<Int_t> track_pdg, int sectorNumber, ROOT::VecOps::RVec<Float_t> track_fitcon, ROOT::VecOps::RVec<Int_t> track_nmatactive, ROOT::VecOps::RVec<Int_t> track_nnullambig,ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt, TH1F *truth_muon_dt_prob, TH1F *truth_muon_E_over_p_prob, TH1F *truth_electron_dt_prob, TH1F *truth_electron_E_over_p_prob, float LHR_cutoff,ROOT::VecOps::RVec<Float_t> plane_primary_x, ROOT::VecOps::RVec<Float_t> plane_primary_y, ROOT::VecOps::RVec<Float_t> plane_primary_z, ROOT::VecOps::RVec<Float_t> plane_pos_x, ROOT::VecOps::RVec<Float_t> plane_pos_y, ROOT::VecOps::RVec<Float_t> plane_pos_z)
{
gErrorIgnoreLevel = kError;

  std::vector<mu2e::TrackEvent> trackEvents;
  trackEvents.reserve(trkSegsInfo.size());

  bool same_size = true;

  if (trkmcsim.size() == trkSegsInfo.size() && trkmcsim.size() == loopHelixInfo.size())
    same_size = true;
  else
    return trackEvents;

  bool is_upstream = false;
  int num_eminus_track = 0;

  for (int track = 0; track < trkSegsInfo.size(); track++)
    {

      if (track_pdg.size() <= track) {
        continue;
      }

      if (track_pdg.at(track) == 11)
	{
	  is_upstream = true;
	  num_eminus_track++;
	}
    }

  for (int track = 0; track < trkSegsInfo.size(); track++)
    {
      
      // create object on the stack and push by value.                                            
      mu2e::TrackEvent trackEvent;

      if (track_pdg.at(track) == 11) // e- fit                                                                
        {
	  
          bool atEntrance = true;
          bool atCenter = true;
          bool atEnd = true;
	  
          float t0err = 999;
          float t0err1 = 999;
          float t0err2 = 999;
	  
	  const std::vector<mu2e::TrkSegInfo>& trkSegInfo = trkSegsInfo.at(track);
	  const std::vector<mu2e::LoopHelixInfo>& loopHelicies = loopHelixInfo.at(track);	  
	  
          for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
            {
	      
              if (trkSegInfo.size() <= track_seg_num || loopHelicies.size() <= track_seg_num){
                std::cerr << "Vector size mismatch!" << std::endl;
                continue;
              }
	    

	      const auto& trkSeg = trkSegInfo.at(track_seg_num);
	      const auto& loopHelix = loopHelicies.at(track_seg_num);
	      
	      //	      if (trkSeg.sid >= 0 && trkSeg.sid <3)
	      //	{
		  if (trkSeg.mom.Z() < 0)
		    {
		      is_upstream = true;
		    }
		  
		  if (trkSeg.sid == 0)
		    {
		      t0err1 = loopHelix.t0err;
		      atEntrance = true;
		      
		    }
		  else if (trkSeg.sid == 1)
		    {
		      t0err = loopHelix.t0err;
		      atCenter = true;
		      trackEvent.set_hit_count(nhits.at(track));
		      trackEvent.set_trk_mom_center(trkSeg.mom.R());
		    }
		  else if (trkSeg.sid == 2)
		    {
		      t0err2 = loopHelix.t0err;
		      atEnd = true;
		      trackEvent.set_trk_mom_exit(trkSeg.mom.R());
		    }
		  //}
	      
	  
	    }
      
	  if (atEntrance == true && atCenter == true && atEnd == true)
	    {

	      for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
                {
	      
		  mu2e::SimInfo parent = findPrimaryParent(trkmcsim.at(track));
		  mu2e::SimInfo trackParent = findTrackParent(trkmcsim.at(track),false);
		  
		  
		  
		  if (calo_dt.size() <= track || calo_edep.size() <= track)
		    {
		      std::cerr << "Vector size mismatch!" << std::endl;
		      continue;
		    }
	      
		  
		  if (trkSegInfo.at(track_seg_num).sid == 0)
		    {

		      const auto& trkSeg = trkSegInfo.at(track_seg_num);
		      const auto& loopHelix = loopHelicies.at(track_seg_num);
		  
		  		      
		      bool pass_trkpid = false;
		      
		      int trkpid;
		      
		      float trkpid_score; // the score that comes out of the log likelihood algorithm for Trk PID                                                                                        
		      
		      if (calo_edep.at(track) / trkSegsInfo.at(track).at(track_seg_num).mom.R() > 0.00001)
			{
			  Int_t Prob_dT_bin = truth_muon_dt_prob->FindFixBin(calo_dt.at(track)); // was at(i)                                                                                            
			  float Prob_dT_mu = truth_muon_dt_prob->GetBinContent(Prob_dT_bin);
			  float Prob_dT_e = truth_electron_dt_prob->GetBinContent(Prob_dT_bin);
			  
			  Int_t Prob_E_over_p_bin = truth_muon_E_over_p_prob->FindFixBin(calo_edep.at(track)/trkSegsInfo.at(track).at(track_seg_num).mom.R());
			  float Prob_E_over_p_mu = truth_muon_E_over_p_prob->GetBinContent(Prob_E_over_p_bin);
			  float Prob_E_over_p_e = truth_electron_E_over_p_prob->GetBinContent(Prob_E_over_p_bin);
			  
			  float LHR = TMath::Log(Prob_dT_e) + TMath::Log(Prob_E_over_p_e) - TMath::Log(Prob_dT_mu) - TMath::Log(Prob_E_over_p_mu);
			  trkpid_score = LHR;
			  if (LHR >= LHR_cutoff)
			    pass_trkpid = true;
			  
			  if (pass_trkpid == true)
			    trkpid = 11;
			  else
			    trkpid = 13;
			}
		      if (is_upstream == false)
			trackEvent.set_upstream(0);
		      else
			trackEvent.set_upstream(-1);
		      
		      trackEvent.set_calo_dt(calo_dt.at(track));
		      trackEvent.set_calo_E(calo_edep.at(track));
		      
		      trackEvent.set_trkpid(trkpid);
		      
		      trackEvent.set_event_num(event_num);
		      trackEvent.set_event_subrun(event_subrun);
		      trackEvent.set_trkqual(trkqual.at(track));
		      
		      trackEvent.set_CrvHitInfoReco(crvcoincs);
		      trackEvent.set_CrvHitInfoMC(crvcoincsmc);
		      
		      std::vector<int> nactive_vec(nactive.begin(),nactive.end());
		      trackEvent.set_nactive(nactive_vec);
		      
		      trackEvent.set_sim_pdg_parent(parent.pdg);
		      trackEvent.set_sim_pdg_parent_mom(parent.mom.R());
		      trackEvent.set_sim_pdg_child(trackParent.pdg);
		      
		      trackEvent.set_sim_parent_x(parent.pos.X()); // note this is cosmic parent. should name method sim_pdg_parent_x                                                                    
		      trackEvent.set_sim_parent_y(parent.pos.Y());
		      trackEvent.set_sim_parent_z(parent.pos.Z());
		      trackEvent.set_nactive0(nactive.at(track));
		      trackEvent.set_trk_mom_entrance(trkSeg.mom.R());
		      trackEvent.set_trkfit_mom(trkSeg.mom);
		      trackEvent.set_trkfit_pos(trkSeg.pos);
		      trackEvent.set_trkfit_entrance_x(trkSeg.pos.X());
		      trackEvent.set_trkfit_entrance_y(trkSeg.pos.Y());
		      trackEvent.set_trkfit_entrance_z(trkSeg.pos.Z());
		      trackEvent.set_trkfit_time(trkSeg.time);


		       float parent_pos_x = parent.pos.X();
		       float parent_pos_y = parent.pos.Y();
		       float parent_pos_z = parent.pos.Z();
		       
		       
		       if (plane_primary_x.size() > 0 && plane_primary_x.size() == plane_pos_x.size())
			 {
			   
			   std::vector<std::pair<int,float>> r;
		      
			   for (int i = 0; i < plane_primary_x.size(); i++)
			     {
			       float radius = TMath::Sqrt(TMath::Power(parent_pos_x-plane_primary_x.at(i),2) + TMath::Power(parent_pos_y-plane_primary_y.at(i),2) + TMath::Power(parent_pos_z-plane_primary_z.at(i),2));
			       
			       std::pair<int, float> pair = {i,radius};
			       r.push_back(pair);
			     }
			   
			   std::sort(r.begin(), r.end(), [](std::pair<int, float> r_a ,std::pair<int, float> r_b) {
			     return r_a.second < r_b.second;
			   });
			   
			   
			   int index = r.at(0).first;
			   

			   std::cout << "plane x = " << plane_pos_x.at(index) << std::endl;
			   std::cout <<	"plane y = " <<	plane_pos_y.at(index) << std::endl;
			   std::cout <<	"plane z = " <<	plane_pos_z.at(index) << std::endl;

			   
			   trackEvent.set_plane_primary_x(plane_primary_x.at(index));
			   trackEvent.set_plane_primary_y(plane_primary_y.at(index));
			   trackEvent.set_plane_primary_z(plane_primary_z.at(index));
			   
			   trackEvent.set_plane_pos_x(plane_pos_x.at(index));
			   trackEvent.set_plane_pos_y(plane_pos_y.at(index));
			   trackEvent.set_plane_pos_z(plane_pos_z.at(index));
			 }
		       else
			 {
			   trackEvent.set_plane_primary_x(-99999);
			   trackEvent.set_plane_primary_y(-99999);
			   trackEvent.set_plane_primary_z(-99999);
			   trackEvent.set_plane_pos_x(-99999);
			   trackEvent.set_plane_pos_y(-99999);
			   trackEvent.set_plane_pos_z(-99999);
			 }

		       
		       
		       
		       
		       trackEvent.set_trkfit_momerr(trkSeg.momerr);
		  
		      trackEvent.set_trkfit_sid(trkSeg.sid);
		      
		      trackEvent.set_loophelix_maxr(loopHelix.maxr);
		      trackEvent.set_loophelix_rad(loopHelix.rad);
		      trackEvent.set_loophelix_lam(loopHelix.lam);
		      trackEvent.set_loophelix_cx(loopHelix.cx);
		      trackEvent.set_loophelix_cy(loopHelix.cy);
		      trackEvent.set_loophelix_phi0(loopHelix.phi0);
		      trackEvent.set_loophelix_t0(loopHelix.t0);
		      trackEvent.set_t0err(t0err);
		      // d0_value = TMath::Sqrt(lh_cx*lh_cx + lh_cy*lh_cy) - TMath::Abs(lh_rad);     
		      trackEvent.set_loophelix_d0(loopHelix.d0);
		      //trackEvent.set_loophelix_tanDip(loopHelixInfo.at(track).at(track_seg_num).tanDip);                                                                                               
		      trackEvent.set_loophelix_tanDip(trkSeg.mom.Z()/TMath::Sqrt(trkSeg.mom.X()*trkSeg.mom.X()+trkSeg.mom.Y()*trkSeg.mom.Y()));
		      trackEvent.set_loophelix_raderr(loopHelix.raderr);
		      trackEvent.set_loophelix_lamerr(loopHelix.lamerr);
		      trackEvent.set_loophelix_cxerr(loopHelix.cxerr);
		      trackEvent.set_loophelix_cyerr(loopHelix.cyerr);
		      trackEvent.set_loophelix_phi0err(loopHelix.phi0err);
		      trackEvent.set_loophelix_t0err(loopHelix.t0err);
		      
		      
		      trackEvents.emplace_back(std::move(trackEvent));
		    }
		}
	      
	    }
	}
    }
  
  return trackEvents;
      
}

  
			      
// this is to do analysis without using trkpid and instead use the truth pid of the track parent particle
std::vector<mu2e::TrackEvent> makeEventTruthPDG(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, std::vector<std::vector<mu2e::SurfaceStepInfo>> trksegsmc,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nhits, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, ROOT::VecOps::RVec<Int_t> trk_status, int event_num, int event_run, int event_subrun, std::vector<mu2e::CrvHitInfoReco> crvcoincs,std::vector<mu2e::CrvHitInfoMC> crvcoincsmc, ROOT::VecOps::RVec<Int_t> track_pdg, int sectorNumber, ROOT::VecOps::RVec<Float_t> track_fitcon, ROOT::VecOps::RVec<Int_t> track_nmatactive, ROOT::VecOps::RVec<Int_t> track_nnullambig,ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt)
{
  
  gErrorIgnoreLevel = kError;

  std::vector<mu2e::TrackEvent> trackEvents;
  trackEvents.reserve(trkSegsInfo.size());
  
  bool same_size = true;
  
  if (trkmcsim.size() == trkSegsInfo.size() && trkmcsim.size() == loopHelixInfo.size() && trkmcsim.size() == trksegsmc.size())
    same_size = true;
  else
    return trackEvents;
  

  bool is_upstream = false;
  int num_eminus_track = 0;

  for (int track = 0; track < trkSegsInfo.size(); track++)
    {
      if (track_pdg.size() <= track) {
        continue;
      }

      int trk_pdg = track_pdg.at(track);
   
      if (trk_pdg == 11)
	num_eminus_track++;
    }

  if (num_eminus_track > 1)
    is_upstream = true;
  
  for (int track = 0; track < trkSegsInfo.size(); track++)
    {

      // Debug all vector sizes before accessing
      //debugPrintVectorInt(track_pdg, "track_pdg");
      //debugPrintVectorVec(trksegsmc, "trksegsmc");
      //debugPrintVectorVec(loopHelixInfo, "loopHelixInfo");

      int trk_pdg = track_pdg.at(track); // pdg of trkfit hypothesis

      // create object on the stack and push by value.
      mu2e::TrackEvent trackEvent;      
      
      if (trk_pdg == 11) // e- fit
	{


	  bool atEntrance = true;
          bool atCenter = true;
          bool atEnd = true;
          bool MCatEntrance = true;
	  bool MCatExit = true;

	  float trk_p_center = -99;
	  float trk_p_exit = -99;
	  
	  float t0err = 999;
          float t0err1 = 999;
          float t0err2 = 999;
          float mc_p_exit = -99;
          float mc_p_ent = -99;
          float trk_p_ent = -99;


	  
          std::vector<mu2e::SurfaceStepInfo> trksegmc(trksegsmc.at(track));

	  
	  for (int mc_index = 0; mc_index < trksegmc.size(); mc_index++)
            {
              if (trksegmc.at(mc_index).sid == 0)
                {
                  MCatEntrance = true;
		  trackEvent.set_mc_mom_entrance(trksegmc.at(mc_index).mom.R());
		}
	      else if (trksegmc.at(mc_index).sid == 2)
		{
		  MCatExit = true;
		  trackEvent.set_mc_mom_exit(trksegmc.at(mc_index).mom.R());
		}
            }


	  const std::vector<mu2e::TrkSegInfo>& trkSegInfo = trkSegsInfo.at(track);
	  const std::vector<mu2e::LoopHelixInfo>& loopHelicies = loopHelixInfo.at(track);
	  
	  for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
	    {

	      if (trkSegInfo.size() <= track_seg_num || loopHelixInfo.at(track).size() <= track_seg_num) {
                std::cerr << "Vector size mismatch!" << std::endl;
                continue;
              }
	      
	      const auto& trkSeg = trkSegInfo.at(track_seg_num);
	      const auto& loopHelix = loopHelicies.at(track_seg_num);


	      // here
	      // if any of the segments in the tracker points in -z direction, eliminate event. Returning an empty vector will do that. 
	      // check quantites at first segment (entrance of tracker)
	      
	      
	      if (trkSeg.sid >= 0 && trkSeg.sid <3)
		{
		  if (trkSeg.mom.Z() < 0)
		    {
		      is_upstream = true;
		    }
		  
		  if (trkSeg.sid == 0)
                    {
                      t0err1 = loopHelix.t0err;
                      atEntrance = true;
		      
		    }
                  else if (trkSegInfo.at(track_seg_num).sid == 1)
                    {
                      t0err = loopHelix.t0err;
                      atCenter = true;

		      trackEvent.set_hit_count(nhits.at(track));
		      trackEvent.set_trk_mom_center(trkSeg.mom.R());
		    }
                  else if (trkSegInfo.at(track_seg_num).sid == 2)
                    {
                      t0err2 = loopHelix.t0err;
                      atEnd = true;
		      trackEvent.set_trk_mom_exit(trkSeg.mom.R());
                    }
		}
	   
		
	    }
	  

	  if (atEntrance == true && atCenter == true && atEnd == true && MCatEntrance == true && MCatExit)
	    {

	      
	      for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
		{

		  // if any of the segments in the tracker points in -z direction, eliminate event. Returning an empty vector will do that.               
		  
		  // check quantites at first segment (entrance of tracker)
		  mu2e::SimInfo parent = findPrimaryParent(trkmcsim.at(track));
		  mu2e::SimInfo trackParent = findTrackParent(trkmcsim.at(track),false); // temporarily using max nh its to find track parent. Occasionally track has no MCRelationship::mother.                      [...]

		 int trkpid = trackParent.pdg; 

		 if (calo_dt.size() <= track || calo_edep.size() <= track || nhits.size() <= track || track_fitcon.size() <= track ||  track_nmatactive.size() <= track || track_nnullambig.size() <= track)
		   {
		     std::cerr << "Vector size mismatch!" << std::endl;
		     continue;
		   }
		 // Debug all vector sizes
		 /*
		 debugPrintVectorFloat(calo_dt, "calo_dt");
		 debugPrintVectorFloat(calo_edep, "calo_edep");
		 debugPrintVectorInt(nhits, "nhits");
		 debugPrintVectorFloat(track_fitcon, "track_fitcon");
		 debugPrintVectorInt(track_nmatactive, "track_nmatactive");
		 debugPrintVectorInt(track_nnullambig, "track_nnullambig");
		 debugPrintVectorInt(trk_status, "trk_status");
		 debugPrintVectorFloat(trkqual, "trkqual");
		 */
		 
		 if (trkSegInfo.at(track_seg_num).sid == 0)
		    {

		      const auto& trkSeg = trkSegInfo.at(track_seg_num);
		      const auto& loopHelix = loopHelicies.at(track_seg_num);
		      
		      if (is_upstream == false)
			trackEvent.set_upstream(0);
		      else
			trackEvent.set_upstream(-1);

		      trackEvent.set_calo_dt(calo_dt.at(track));
		      trackEvent.set_calo_E(calo_edep.at(track));
		      trackEvent.set_trk_status(trk_status.at(track));
		      trackEvent.set_trkpid(trkpid);
		      trackEvent.set_sector_number(sectorNumber); // location of first MC steps
		      trackEvent.set_event_num(event_num);
		      trackEvent.set_event_subrun(event_subrun);
		      trackEvent.set_trkqual(trkqual.at(track)); 
		      // printSimInfo(trkmcsim, event_num, event_subrun);
		      trackEvent.set_CrvHitInfoReco(crvcoincs);
		      trackEvent.set_CrvHitInfoMC(crvcoincsmc);

		      std::vector<int> nactive_vec(nactive.begin(),nactive.end());
		      std::vector<int> nhits_vec(nhits.begin(),nhits.end());
		      
		      trackEvent.set_nactive(nactive_vec);
		      trackEvent.set_trk_nmatactive0(track_nmatactive.at(track));
		      trackEvent.set_trk_fitcon(track_fitcon.at(track));
		      trackEvent.set_nhits(nhits_vec);
		      trackEvent.set_trk_nnullambig0(track_nnullambig.at(track));

		      trackEvent.set_sim_matched_hits(trackParent.nhits);
		      trackEvent.set_sim_active_matched_hits(trackParent.nactive);
		      trackEvent.set_sim_rank(trackParent.rank);
		      trackEvent.set_sim_pdg_parent(parent.pdg);
		      trackEvent.set_sim_pdg_parent_mom(parent.mom.R());
		      trackEvent.set_sim_pdg_child(trackParent.pdg);
		      trackEvent.set_sim_startCode(trackParent.startCode);
		      trackEvent.set_sim_stopCode(trackParent.stopCode);
		      trackEvent.set_sim_gen(trackParent.gen);
		      
		      trackEvent.set_sim_parent_x(parent.pos.X()); // note this is cosmic parent. should name method sim_pdg_parent_x
		      trackEvent.set_sim_parent_y(parent.pos.Y());
		      trackEvent.set_sim_parent_z(parent.pos.Z());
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
		      trackEvent.set_trkfit_time(trkSeg.time);
		      trackEvent.set_trkfit_momerr(trkSeg.momerr);
		      trackEvent.set_trkfit_inbounds(trkSeg.inbounds);
		      
		      trackEvent.set_trkfit_gap(trkSeg.gap);
		      trackEvent.set_trkfit_early(trkSeg.early);
		      trackEvent.set_trkfit_late(trkSeg.late);
		      trackEvent.set_trkfit_sid(trkSeg.sid);
		      trackEvent.set_trkfit_sindex(trkSeg.sindex);


		      
		  // set loophelix info for trackEvent
		      trackEvent.set_loophelix_maxr(loopHelix.maxr);
		      trackEvent.set_loophelix_rad(loopHelix.rad);
		      trackEvent.set_loophelix_lam(loopHelix.lam);
		      trackEvent.set_loophelix_cx(loopHelix.cx);
		      trackEvent.set_loophelix_cy(loopHelix.cy);
		      trackEvent.set_loophelix_phi0(loopHelix.phi0);
		      trackEvent.set_loophelix_t0(loopHelix.t0);
		      trackEvent.set_t0err(t0err1);
		      // d0_value = TMath::Sqrt(lh_cx*lh_cx + lh_cy*lh_cy) - TMath::Abs(lh_rad);
		      trackEvent.set_loophelix_d0(loopHelix.d0);
		      //trackEvent.set_loophelix_tanDip(loopHelixInfo.at(track).at(track_seg_num).tanDip);
		      trackEvent.set_loophelix_tanDip(trkSeg.mom.Z()/TMath::Sqrt(trkSeg.mom.X()*trkSeg.mom.X()+trkSeg.mom.Y()*trkSeg.mom.Y()));
		      trackEvent.set_loophelix_raderr(loopHelix.raderr);
		      trackEvent.set_loophelix_lamerr(loopHelix.lamerr);
		      trackEvent.set_loophelix_cxerr(loopHelix.cxerr);
		      trackEvent.set_loophelix_cyerr(loopHelix.cyerr);
		      trackEvent.set_loophelix_phi0err(loopHelix.phi0err);
		      trackEvent.set_loophelix_t0err(loopHelix.t0err);
		      
		      trackEvents.emplace_back(std::move(trackEvent));
		      //trackEvents.push_back(trackEvent);
		    }
		  }
		}
	}
    }
  
  return trackEvents;
  
}


std::vector<mu2e::TrackEvent> makeEventTruthPDG_Plane(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, std::vector<std::vector<mu2e::SurfaceStepInfo>> trksegsmc,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nhits, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, ROOT::VecOps::RVec<Int_t> trk_status, int event_num, int event_run, int event_subrun, std::vector<mu2e::CrvHitInfoReco>crvcoincs,std::vector<mu2e::CrvHitInfoMC> crvcoincsmc, ROOT::VecOps::RVec<Int_t> track_pdg, int sectorNumber, ROOT::VecOps::RVec<Float_t> track_fitcon, ROOT::VecOps::RVec<Int_t> track_nmatactive, ROOT::VecOps::RVec<Int_t> track_nnullambig,ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt,ROOT::VecOps::RVec<Float_t> plane_primary_x, ROOT::VecOps::RVec<Float_t> plane_primary_y, ROOT::VecOps::RVec<Float_t> plane_primary_z, ROOT::VecOps::RVec<Float_t> plane_pos_x, ROOT::VecOps::RVec<Float_t> plane_pos_y, ROOT::VecOps::RVec<Float_t> plane_pos_z)
{

  bool debug = false;

  if (debug) { std::cout << "Debug mode is ON: printing extra information!" << std::endl;}

  gErrorIgnoreLevel = kError;


  
  std::vector<mu2e::TrackEvent> trackEvents;
  trackEvents.reserve(trkSegsInfo.size());

  if (debug) { std::cout << "Defines #1" << std::endl;}
  
  bool same_size = true;
  
  if (trkmcsim.size() == trkSegsInfo.size() && trkmcsim.size() == loopHelixInfo.size() && trkmcsim.size() == trksegsmc.size())
    same_size = true;
  else
    return trackEvents;
  

  bool is_upstream = false;
  int num_eminus_track = 0;

  for (int track = 0; track < trkSegsInfo.size(); track++)
    {

      if (track_pdg.size() <= track) {
        continue;
      }

      int trk_pdg = track_pdg.at(track);
   
      if (trk_pdg == 11)
	num_eminus_track++;
    }

  if (debug) { std::cout << "Defines #2" << std::endl;}

  if (num_eminus_track > 1)
    is_upstream = true;
  
  for (int track = 0; track < trkSegsInfo.size(); track++)
    {

      int trk_pdg = track_pdg.at(track); // pdg of trkfit hypothesis

      // create object on the stack and push by value.
      mu2e::TrackEvent trackEvent;      
      
      if (trk_pdg == 11) // e- fit
	{


	  bool atEntrance = false;
          bool atCenter = false;
          bool atEnd = false;
          bool MCatEntrance = false;
	  bool MCatCenter = false;
	  bool MCatExit = false;

	  float trk_p_center = -99;
	  float trk_p_exit = -99;
	  
	  float t0err = 999;
          float t0err1 = 999;
          float t0err2 = 999;
          float mc_p_exit = -99;
          float mc_p_ent = -99;
          float trk_p_ent = -99;
	  //float t0 = 999;
	  float t1 = -999;
	  

	  std::vector<mu2e::SurfaceStepInfo> trksegmc(trksegsmc.at(track));


	  for (int mc_index = 0; mc_index < trksegmc.size(); mc_index++)
            {
              if (trksegmc.at(mc_index).sid == 0)
                {
                  MCatEntrance = true;
		  trackEvent.set_mc_mom_entrance(trksegmc.at(mc_index).mom.R());
		}
	      else if (trksegmc.at(mc_index).sid == 1)
		{
		  MCatCenter = true;
		}
	      else if (trksegmc.at(mc_index).sid == 2)
		{
		  MCatExit = true;
		  trackEvent.set_mc_mom_exit(trksegmc.at(mc_index).mom.R());
		}

            }




	  if (debug) { std::cout << "Defines #3" << std::endl;}
	  
	  const std::vector<mu2e::TrkSegInfo>& trkSegInfo = trkSegsInfo.at(track);
	  const std::vector<mu2e::LoopHelixInfo>& loopHelicies = loopHelixInfo.at(track);

	  if (debug) { std::cout << "Defines #4" << std::endl;}
	  for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
	    {

	      if (debug) { std::cout << "Defines #5" << std::endl;}
	      if (trkSegInfo.size() <= track_seg_num || loopHelixInfo.at(track).size() <= track_seg_num) {
                std::cerr << "Vector size mismatch!" << std::endl;
                continue;
              }

	      if (debug) { std::cout << "Defines #6" << std::endl;}
	      const auto& trkSeg = trkSegInfo.at(track_seg_num);
	      const auto& loopHelix = loopHelicies.at(track_seg_num);

	      if (debug) { std::cout << "Defines #7" << std::endl;}
	      // here
	      // if any of the segments in the tracker points in -z direction, eliminate event. Returning an empty vector will do that. 
	      // check quantites at first segment (entrance of tracker)
	      
	      
	      //	      if (trkSeg.sid >= 0 && trkSeg.sid <3)
	      //	{
		  if (trkSeg.mom.Z() < 0)
		    {
		      is_upstream = true;
		    }
		  
		  if (trkSeg.sid == 0)
                    {
                      t0err1 = loopHelix.t0err;
                      atEntrance = true;
		      
		    }
                  else if (trkSegInfo.at(track_seg_num).sid == 1)
                    {
                      t0err = loopHelix.t0err;
                      atCenter = true;

		      trackEvent.set_hit_count(nhits.at(track));
		      trackEvent.set_trk_mom_center(trkSeg.mom.R());
		      t1 = loopHelix.t0;

		    }
                  else if (trkSegInfo.at(track_seg_num).sid == 2)
                    {
                      t0err2 = loopHelix.t0err;
                      atEnd = true;
		      trackEvent.set_trk_mom_exit(trkSeg.mom.R());
                    }
		  //}

	      
		
	    }

	  if (debug) { std::cout << "Defines #8" << std::endl;}

	  if (atEntrance == true && atCenter == true && atEnd == true && MCatEntrance == true && MCatCenter == true && MCatExit == true)
	    {

	      
	      for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
		{

		  // if any of the segments in the tracker points in -z direction, eliminate event. Returning an empty vector will do that.               
		  
		  // check quantites at first segment (entrance of tracker)
		  mu2e::SimInfo parent = findPrimaryParent(trkmcsim.at(track));
		  mu2e::SimInfo trackParent = findTrackParent(trkmcsim.at(track),false); // temporarily using max nh its to find track parent. Occasionally track has no MCRelationship::mother.                      [...]

		 int trkpid = trackParent.pdg; 

		 if (debug) { std::cout << "Defines #9" << std::endl;}
		 if (calo_dt.size() <= track || calo_edep.size() <= track || nhits.size() <= track || track_fitcon.size() <= track ||  track_nmatactive.size() <= track || track_nnullambig.size() <= track)
		   {
		     std::cerr << "Vector size mismatch!" << std::endl;
		     continue;
		   }

		 if (trkSegInfo.at(track_seg_num).sid == 0)
		    {
			      
		      const auto& trkSeg = trkSegInfo.at(track_seg_num);
		      const auto& loopHelix = loopHelicies.at(track_seg_num);

		      if (debug) { std::cout << "Defines #10" << std::endl;}
		      
		      if (is_upstream == false)
			trackEvent.set_upstream(0);
		      else
			trackEvent.set_upstream(-1);

		      
		      trackEvent.set_calo_dt(calo_dt.at(track));
		      trackEvent.set_calo_E(calo_edep.at(track));
		      trackEvent.set_trk_status(trk_status.at(track));
		      trackEvent.set_trkpid(trkpid);
		      trackEvent.set_sector_number(sectorNumber); // location of first MC steps
		      trackEvent.set_event_num(event_num);
		      trackEvent.set_event_subrun(event_subrun);
		      trackEvent.set_trkqual(trkqual.at(track)); 
		      // printSimInfo(trkmcsim, event_num, event_subrun);
		      trackEvent.set_CrvHitInfoReco(crvcoincs);
		      trackEvent.set_CrvHitInfoMC(crvcoincsmc);

		      std::vector<int> nactive_vec(nactive.begin(),nactive.end());
		      std::vector<int> nhits_vec(nhits.begin(),nhits.end());

		      if (debug) { std::cout << "Defines #11" << std::endl;}
		      
		      trackEvent.set_nactive(nactive_vec);
		      trackEvent.set_trk_nmatactive0(track_nmatactive.at(track));
		      trackEvent.set_trk_fitcon(track_fitcon.at(track));
		      trackEvent.set_nhits(nhits_vec);
		      trackEvent.set_trk_nnullambig0(track_nnullambig.at(track));

		      trackEvent.set_sim_matched_hits(trackParent.nhits);
		      trackEvent.set_sim_active_matched_hits(trackParent.nactive);
		      trackEvent.set_sim_rank(trackParent.rank);
		      trackEvent.set_sim_pdg_parent(parent.pdg);
		      trackEvent.set_sim_pdg_parent_mom(parent.mom.R());
		      trackEvent.set_sim_pdg_child(trackParent.pdg);
		      trackEvent.set_sim_startCode(trackParent.startCode);
		      trackEvent.set_sim_stopCode(trackParent.stopCode);
		      trackEvent.set_sim_gen(trackParent.gen);

		      trackEvent.set_sim_parent_x(parent.pos.X()); // note this is cosmic parent. should name method sim_pdg_parent_x
		      trackEvent.set_sim_parent_y(parent.pos.Y());
		      trackEvent.set_sim_parent_z(parent.pos.Z());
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
		      trackEvent.set_trkfit_time(trkSeg.time);
		      trackEvent.set_trkfit_momerr(trkSeg.momerr);
		      trackEvent.set_trkfit_inbounds(trkSeg.inbounds);
		      
		      trackEvent.set_trkfit_gap(trkSeg.gap);
		      trackEvent.set_trkfit_early(trkSeg.early);
		      trackEvent.set_trkfit_late(trkSeg.late);
		      trackEvent.set_trkfit_sid(trkSeg.sid);
		      trackEvent.set_trkfit_sindex(trkSeg.sindex);


		      float parent_pos_x = parent.pos.X();
                  float parent_pos_y = parent.pos.Y();
                  float parent_pos_z = parent.pos.Z();

		  if (debug) { std::cout << "Defines #12" << std::endl;}
		  
                  if (plane_primary_x.size() > 0)
                    {

                      std::vector<std::pair<int,float>> r;

                      for (int i = 0; i < plane_primary_x.size(); i++)
                        {
                          float radius = TMath::Sqrt(TMath::Power(parent_pos_x-plane_primary_x.at(i),2) + TMath::Power(parent_pos_y-plane_primary_y.at(i),2) + TMath::Power(parent_pos_z-plane_primary_z.at(i),2));

                          std::pair<int, float> pair = {i,radius};
                          r.push_back(pair);
                        }

		      std::sort(r.begin(), r.end(), [](std::pair<int, float> r_a ,std::pair<int, float> r_b) {
                        return r_a.second < r_b.second;
                      });
		      if (debug) { std::cout << "Defines #13" << std::endl;}

                      int index = r.at(0).first;


                      trackEvent.set_plane_primary_x(plane_primary_x.at(index));
                      trackEvent.set_plane_primary_y(plane_primary_y.at(index));
                      trackEvent.set_plane_primary_z(plane_primary_z.at(index));

		      trackEvent.set_plane_pos_x(plane_pos_x.at(index));
                      trackEvent.set_plane_pos_y(plane_pos_y.at(index));
                      trackEvent.set_plane_pos_z(plane_pos_z.at(index));
                    }
                  else
                    {
                      trackEvent.set_plane_primary_x(-99999);
                      trackEvent.set_plane_primary_y(-99999);
                      trackEvent.set_plane_primary_z(-99999);
		      trackEvent.set_plane_pos_x(-99999);
                      trackEvent.set_plane_pos_y(-99999);
                      trackEvent.set_plane_pos_z(-99999);
                    }
		      
		  // set loophelix info for trackEvent
		      trackEvent.set_loophelix_maxr(loopHelix.maxr);
		      trackEvent.set_loophelix_rad(loopHelix.rad);
		      trackEvent.set_loophelix_lam(loopHelix.lam);
		      trackEvent.set_loophelix_cx(loopHelix.cx);
		      trackEvent.set_loophelix_cy(loopHelix.cy);
		      trackEvent.set_loophelix_phi0(loopHelix.phi0);
		      trackEvent.set_loophelix_t0(t1);
		      trackEvent.set_t0err(t0err);
		      // d0_value = TMath::Sqrt(lh_cx*lh_cx + lh_cy*lh_cy) - TMath::Abs(lh_rad);
		      trackEvent.set_loophelix_d0(loopHelix.d0);
		      //trackEvent.set_loophelix_tanDip(loopHelixInfo.at(track).at(track_seg_num).tanDip);
		      trackEvent.set_loophelix_tanDip(trkSeg.mom.Z()/TMath::Sqrt(trkSeg.mom.X()*trkSeg.mom.X()+trkSeg.mom.Y()*trkSeg.mom.Y()));
		      trackEvent.set_loophelix_raderr(loopHelix.raderr);
		      trackEvent.set_loophelix_lamerr(loopHelix.lamerr);
		      trackEvent.set_loophelix_cxerr(loopHelix.cxerr);
		      trackEvent.set_loophelix_cyerr(loopHelix.cyerr);
		      trackEvent.set_loophelix_phi0err(loopHelix.phi0err);
		      trackEvent.set_loophelix_t0err(t0err);

		      if (debug) { std::cout << "Defines #14" << std::endl;}
		      trackEvents.emplace_back(std::move(trackEvent));

		      }
		  }
		}
	}
    }

  if (debug) { std::cout << "Defines #15" << std::endl;}
  return trackEvents;
  
}

  

std::vector<mu2e::TrackEvent> makeEventTrackPID(std::vector<std::vector<mu2e::SimInfo>> trkmcsim,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, int event_num, int event_run, int event_subrun, std::vector<mu2e::CrvHitInfoReco> crvcoincs,std::vector<mu2e::CrvHitInfoMC> crvcoincsmc, ROOT::VecOps::RVec<Int_t> track_pdg, ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt, int requested_trkpid)
{


  gErrorIgnoreLevel = kError;
  
  std::vector<mu2e::TrackEvent> trackEvents;
  trackEvents.reserve(trkSegsInfo.size());
  
  bool same_size = true;
  
  if (trkmcsim.size() == trkSegsInfo.size() && trkmcsim.size() == loopHelixInfo.size())
    same_size = true;
  else
    return trackEvents;


  bool is_upstream = false;
  int num_eminus_track = 0;
  
  for (int track = 0; track < trkSegsInfo.size(); track++)
    {
      if (track_pdg.size() <= track) {
        continue;
      }

      int trk_pdg = track_pdg.at(track);
   
      if (trk_pdg == 11)
	num_eminus_track++;
    }


  if (num_eminus_track > 1)
   is_upstream = true;

  for (int track = 0; track < trkSegsInfo.size(); track++)
    {

      int trk_pdg = track_pdg.at(track); // pdg of trkfit hypothesis

      // create object on the stack and push by value.
      mu2e::TrackEvent trackEvent;

      if (trk_pdg == requested_trkpid)
	{
	  bool atEntrance = true;
          bool atCenter = true;
          bool atEnd = true;
	  float t0err = 999;
          float t0err1 = 999;
          float t0err2 = 999;

	  const std::vector<mu2e::TrkSegInfo>& trkSegInfo = trkSegsInfo.at(track);
	  const std::vector<mu2e::LoopHelixInfo>& loopHelicies = loopHelixInfo.at(track);
	  
	  for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
	    {
	      
	      if (trkSegInfo.size() <= track_seg_num || loopHelixInfo.at(track).size() <= track_seg_num) {
                std::cerr << "Vector size mismatch!" << std::endl;
                continue;
              }
	      
	      const auto& trkSeg = trkSegInfo.at(track_seg_num);
	      const auto& loopHelix = loopHelicies.at(track_seg_num);
	      
	      
	      if (trkSeg.sid >= 0 && trkSeg.sid <3)
		{
		  if (trkSeg.mom.Z() < 0)
		    {
		      is_upstream = true;
		    }
		  
		  if (trkSeg.sid == 0)
		    {
		      t0err1 = loopHelix.t0err;
		      atEntrance = true;
		    }
		  else if (trkSeg.sid == 1)
		    {
		      t0err = loopHelix.t0err;
		      atCenter = true;
		      trackEvent.set_trk_mom_center(trkSeg.mom.R());
		    }
		  else if (trkSeg.sid == 2)
		    {
		      t0err2 = loopHelix.t0err;
		      atEnd = true;
		      trackEvent.set_trk_mom_exit(trkSeg.mom.R());
		    }
		}
	
	      
	    }
	  
	  
	  if (atEntrance == true && atCenter == true && atEnd == true)
	    {

	      for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
		{

		  mu2e::SimInfo parent = findPrimaryParent(trkmcsim.at(track));
		  mu2e::SimInfo trackParent = findTrackParent(trkmcsim.at(track),false); // temporarily using max nh its to find track parent. Occasionally track has no MCRelationship::mother.                      [...]

		 int trkpid = trackParent.pdg; 

		 if (calo_dt.size() <= track || calo_edep.size() <= track)
		   {
		     std::cerr << "Vector size mismatch!" << std::endl;
		     continue;
		   }


		 if (trkSegInfo.at(track_seg_num).sid == 0)
		    {
			      
		      const auto& trkSeg = trkSegInfo.at(track_seg_num);
		      const auto& loopHelix = loopHelicies.at(track_seg_num);

		      if (requested_trkpid == trackParent.pdg)
			{
		      
			  if (is_upstream == false)
			    trackEvent.set_upstream(0);
			  else
			    trackEvent.set_upstream(-1);
			  
			  trackEvent.set_calo_dt(calo_dt.at(track));
			  trackEvent.set_calo_E(calo_edep.at(track));
			  trackEvent.set_trkpid(trkpid);
			  trackEvent.set_event_num(event_num);
			  trackEvent.set_event_subrun(event_subrun);
			  trackEvent.set_trkqual(trkqual.at(track)); 
			  // printSimInfo(trkmcsim, event_num, event_subrun);
			  trackEvent.set_CrvHitInfoReco(crvcoincs);
			  trackEvent.set_CrvHitInfoMC(crvcoincsmc);
			  
			  std::vector<int> nactive_vec(nactive.begin(),nactive.end());
			  trackEvent.set_sim_matched_hits(trackParent.nhits);
			  trackEvent.set_sim_active_matched_hits(trackParent.nactive);
			  trackEvent.set_sim_rank(trackParent.rank);
			  trackEvent.set_sim_pdg_parent(parent.pdg);
			  trackEvent.set_sim_pdg_parent_mom(parent.mom.R());
			  trackEvent.set_sim_pdg_child(trackParent.pdg);
			  trackEvent.set_sim_startCode(trackParent.startCode);
			  trackEvent.set_sim_stopCode(trackParent.stopCode);
			  trackEvent.set_sim_gen(trackParent.gen);
		      
			  trackEvent.set_sim_parent_x(parent.pos.X()); // note this is cosmic parent. should name method sim_pdg_parent_x
			  trackEvent.set_sim_parent_y(parent.pos.Y());
			  trackEvent.set_sim_parent_z(parent.pos.Z());
			  trackEvent.set_nactive0(nactive.at(track));
			  
			  trackEvent.set_trk_mom_entrance(trkSeg.mom.R());
			  trackEvent.set_trkfit_mom(trkSeg.mom);
			  trackEvent.set_trkfit_pos(trkSeg.pos);
			  
			  trackEvent.set_trkfit_entrance_x(trkSeg.pos.X());
			  trackEvent.set_trkfit_entrance_y(trkSeg.pos.Y());
			  trackEvent.set_trkfit_entrance_z(trkSeg.pos.Z());
			  trackEvent.set_trkfit_time(trkSeg.time);
			  trackEvent.set_trkfit_momerr(trkSeg.momerr);
			  trackEvent.set_trkfit_inbounds(trkSeg.inbounds);
			  
			  trackEvent.set_trkfit_gap(trkSeg.gap);
			  trackEvent.set_trkfit_early(trkSeg.early);
			  trackEvent.set_trkfit_late(trkSeg.late);
			  trackEvent.set_trkfit_sid(trkSeg.sid);
			  trackEvent.set_trkfit_sindex(trkSeg.sindex);

			  trackEvent.set_loophelix_maxr(loopHelix.maxr);
			  trackEvent.set_loophelix_rad(loopHelix.rad);
			  trackEvent.set_loophelix_lam(loopHelix.lam);
			  trackEvent.set_loophelix_cx(loopHelix.cx);
			  trackEvent.set_loophelix_cy(loopHelix.cy);
			  trackEvent.set_loophelix_phi0(loopHelix.phi0);
			  trackEvent.set_loophelix_t0(loopHelix.t0);
			  trackEvent.set_t0err(t0err);
			  // d0_value = TMath::Sqrt(lh_cx*lh_cx + lh_cy*lh_cy) - TMath::Abs(lh_rad);
			  trackEvent.set_loophelix_d0(loopHelix.d0);
			  
			  trackEvent.set_loophelix_tanDip(trkSeg.mom.Z()/TMath::Sqrt(trkSeg.mom.X()*trkSeg.mom.X()+trkSeg.mom.Y()*trkSeg.mom.Y()));
			  trackEvent.set_loophelix_raderr(loopHelix.raderr);
			  trackEvent.set_loophelix_lamerr(loopHelix.lamerr);
			  trackEvent.set_loophelix_cxerr(loopHelix.cxerr);
			  trackEvent.set_loophelix_cyerr(loopHelix.cyerr);
			  trackEvent.set_loophelix_phi0err(loopHelix.phi0err);
			  trackEvent.set_loophelix_t0err(loopHelix.t0err);
			  
			  trackEvents.emplace_back(std::move(trackEvent));
			  //trackEvents.push_back(trackEvent);
			}
		    }
		}
	    }
	  
	}
    }
  
  return trackEvents;
      
}
	  
std::vector<mu2e::TrackEvent> printSimInfo(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, int event_num, int event_subrun)
{

  bool debug = true;
  
  std::vector<mu2e::TrackEvent> trackEvents={};

  if (debug)
    {
      // can print for any events
      if ((event_num == 179399 && event_subrun == 9935) || (event_num == 24297 && event_subrun == 55948) || (event_num == 367451 && event_subrun == 4157))
	{
	  
	  std::cout << "print here" << std::endl;
	  std::cout << "============= particles in genealogy for event = " << event_num << " and subrun = " << event_subrun << " ================ " << std::endl;
	  

	  for (int index = 0; index < trkmcsim.size(); index++)
	    {

	      std::vector<mu2e::SimInfo> genealogy = trkmcsim.at(index);
	      
	      for (int particle_index = 0; particle_index < genealogy.size(); particle_index++)
		{
		  
		  std::cout << "============= particle with pdg = " << genealogy.at(particle_index).pdg << " and rank = " << genealogy.at(particle_index).rank << std::endl;
		  std::cout << "particle index = " << genealogy.at(particle_index).index << std::endl;
		  std::cout << "particle rank = " << genealogy.at(particle_index).rank << std::endl;
		  std::cout << "particle nhits = " << genealogy.at(particle_index).nhits << std::endl;
		  std::cout << "particle mom magnitude = " << genealogy.at(particle_index).mom.R() << std::endl;
		  std::cout << "particle end mom magnitude = " << genealogy.at(particle_index).endmom.R() << std::endl;
		}
	    }
	}
        
       }
	  
  
  return trackEvents;

}

/*
std::vector<float> convertRVecFloatToVector(ROOT::VecOps::RVec<Float_t> rvec)
{
  std::vector<float> vec = {};
 
  for (int i = 0; i < rvec.size(); i++)
    {
      vec.push_back(rvec.at(i));
    }
 

  return vec;
}

std::vector<int> convertRVecIntToVector(ROOT::VecOps::RVec<Int_t> rvec)
{
  std::vector<int> vec = {};
 
  for (int i = 0; i < rvec.size(); i++)
    {
      vec.push_back(rvec.at(i));
    }
 
  
  return vec;
}
*/
// need to place a filter after to ensure size isn't 0. 
mu2e::SimInfo findTrackParent(std::vector<mu2e::SimInfo> genealogy, bool debug)
{

  int index_of_max_nhits = -1;
  int max_nhits = -1;
    
  for (int mc_index = 0; mc_index < genealogy.size(); mc_index++)
    {

      if (debug)
	{
	  std::cout << "mc index = " << mc_index << std::endl;
	  std::cout << "nhits = " << genealogy.at(mc_index).nhits << std::endl;
	  std::cout << "nhits = " << genealogy.at(mc_index).pdg << std::endl;
	}
	  
     
      
      if (genealogy.at(mc_index).nhits > max_nhits)
	{
	  max_nhits = genealogy.at(mc_index).nhits;
	  index_of_max_nhits = mc_index;
	}
    }

  if (index_of_max_nhits >= 0) {
    return genealogy.at(index_of_max_nhits);
  } else {
    std::cerr << "DEBUG: index_of_max_nhits < 0" << std::endl;
    return mu2e::SimInfo();
  }
  
}


/*
mu2e::SimInfo findTrackParent(std::vector<mu2e::SimInfo> genealogy)
{

  //trkmcsim.trkrel._rel==0
  
  int index_of_max_nhits = -1;
  int max_nhits = -1;
    
  for (int mc_index = 0; mc_index < genealogy.size(); mc_index++)
    {
      if (genealogy.at(mc_index).trkrel.relationship()==0) 
	{
	  index_of_max_nhits = mc_index;
	}
    }
      
  return genealogy.at(index_of_max_nhits);
  
}
*/

/*
int findTrackParentIndex(std::vector<mu2e::SimInfo> genealogy)
{

  int index_of_max_nhits = -1;
  int max_nhits = -1;

  for (int mc_index = 0; mc_index < genealogy.size(); mc_index++)
    {
      if (genealogy.at(mc_index).trkrel.relationship()==0)
        {
          index_of_max_nhits = mc_index;
        }
    }

  return index_of_max_nhits;

}
*/
mu2e::SimInfo findPrimaryParent(std::vector<mu2e::SimInfo> genealogy)
{

  bool debug = false;

  if (debug)
    std::cout << "size geneaology = " << genealogy.size() << std::endl;
  
  int min_rank = 9999;
  int index = -1;
        
  mu2e::SimInfo particle;
  
  std::sort(genealogy.begin(), genealogy.end(), [](const mu2e::SimInfo particle_a , const mu2e::SimInfo particle_b) {
    return particle_a.rank < particle_b.rank;
  });
  
  std::vector<mu2e::SimInfo> particles_rank_neg1 = {};
  
  for (int particle_index = 0; particle_index < genealogy.size(); particle_index++)
    {
      if(genealogy.at(particle_index).rank == -1)
	particles_rank_neg1.push_back(genealogy.at(particle_index));
    }
  
  std::sort(particles_rank_neg1.begin(), particles_rank_neg1.end(), [](const mu2e::SimInfo particle_a , const mu2e::SimInfo particle_b) {
    return particle_a.mom.R() > particle_b.mom.R();
  });

  std::sort(genealogy.begin(), genealogy.end(), [](const mu2e::SimInfo particle_a , const mu2e::SimInfo particle_b) {
    return particle_a.mom.R() > particle_b.mom.R();
  });

  //if (particles_rank_neg1.size() > 0)
  //return particles_rank_neg1.at(0);
  //else
  return genealogy.at(0);
}


// track goodRunSubrun /Users/natalie/mu2e_MDC2020an/cosmicRate/output_dir/EventSubrunIgnore.txt
// when running 90, do this
std::vector<mu2e::TrackEvent> tracks_bad_runSubrun(std::vector<mu2e::TrackEvent> trackEvents, std::vector<int> event_num, std::vector<int> event_subrun)
{

  //debugPrintVectorVec(trackEvents, "trackEvents");
  //debugPrintVectorVec(event_num, "event_num");
  //debugPrintVectorVec(event_subrun, "event_subrun");

  bool good_runSubrun = true;
 std::vector<mu2e::TrackEvent> _trackEvents = {};

 for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
   {
     for (int num = 0; num < event_num.size(); num++)
       {
         if (trackEvents.at(trackEvent).get_event_num() == event_num.at(num) && trackEvents.at(trackEvent).get_event_subrun() == event_subrun.at(num))
           {
             //      std::cout << "skipping event " << event_num.at(num) << " subrun " << event_subrun.at(num) << std::endl;                                                                            [...]
             good_runSubrun = false;
           }
       }


     if (good_runSubrun)
       _trackEvents.push_back(trackEvents.at(trackEvent));
   }

 return _trackEvents;
}


// when running 10, do this
std::vector<mu2e::TrackEvent> tracks_good_runSubrun(std::vector<mu2e::TrackEvent> trackEvents, std::vector<int> event_num, std::vector<int> event_subrun)
{

  //debugPrintVectorVec(trackEvents, "trackEvents");
  //debugPrintVectorVec(event_num, "event_num");
  //debugPrintVectorVec(event_subrun, "event_subrun");

  bool good_runSubrun = false;
 std::vector<mu2e::TrackEvent> _trackEvents = {};
 
 for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
   {
     for (int num = 0; num < event_num.size(); num++)
       {
	 if (trackEvents.at(trackEvent).get_event_num() == event_num.at(num) && trackEvents.at(trackEvent).get_event_subrun() == event_subrun.at(num))
	   {
	     //	     std::cout << "skipping event " << event_num.at(num) << " subrun " << event_subrun.at(num) << std::endl;
	     good_runSubrun = true;
	   }
       }
   

     if (good_runSubrun)
       _trackEvents.push_back(trackEvents.at(trackEvent));
   }

 return _trackEvents;
}
 

std::vector<mu2e::TrackEvent> tracks_pass_upstream(std::vector<mu2e::TrackEvent> trackEvents)
{
  //    std::cout << "in pass upstream" << std::endl;

  //debugPrintVectorVec(trackEvents, "trackEvents");

  std::vector<mu2e::TrackEvent> _trackEvents = {};

  for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
    {

      if(trackEvents.at(trackEvent).get_upstream() > -1)
	_trackEvents.push_back(trackEvents.at(trackEvent));
    }

  //    std::cout << "after pass upstream" << std::endl;

  return _trackEvents;
}


  
std::vector<mu2e::TrackEvent> tracks_pass_nactive(std::vector<mu2e::TrackEvent> trackEvents, float nactive_cut)
{

  //    std::cout << "in pass nactive" << std::endl;
  
  //debugPrintVectorVec(trackEvents, "trackEvents");

  std::vector<mu2e::TrackEvent> _trackEvents = {};


  for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
    {

      bool pass = true;
      //      if (trackEvents.at(trackEvent).get_event_num() == 100113 && trackEvents.at(trackEvent).get_event_num() == 73283)
      //std::cout << "Event 100113 here 1" << std::endl;

      std::vector<int> nactive_track = trackEvents.at(trackEvent).get_nactive();
      //debugPrintVectorVec(nactive_track, "nactive_track");
      for (int n = 0; n < nactive_track.size(); n++)
	{
	  if (nactive_track.at(n) < nactive_cut)
	    {
	      pass = false;
	    }
	}

      if (pass == true)
	_trackEvents.push_back(trackEvents.at(trackEvent));
    }

  //  std::cout << "after pass anctive" << std::endl;
  
  return _trackEvents;

}

std::vector<mu2e::TrackEvent> tracks_pass_demfit_t0(std::vector<mu2e::TrackEvent> trackEvents, float demfit_t0_min_cut, float demfit_t0_max_cut)
{

  //  std::cout << "in pass t0" << std::endl;
  //debugPrintVectorVec(trackEvents, "trackEvents");
  std::vector<mu2e::TrackEvent> trackEvents_ = {};

  int total_pass = 0;
  for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
    {
      //      if (trackEvents.at(trackEvent).get_event_num() == 100113 && trackEvents.at(trackEvent).get_event_num() == 73283)
      //std::cout << "Event 100113 here 2" << std::endl;
	
      if (trackEvents.at(trackEvent).get_trkfit_time() > demfit_t0_min_cut && trackEvents.at(trackEvent).get_trkfit_time() < demfit_t0_max_cut)
	trackEvents_.push_back(trackEvents.at(trackEvent));
    }

  //  std::cout << "after pass t0" << std::endl;
  return trackEvents_;
  
 }

std::vector<mu2e::TrackEvent> tracks_pass_lh_maxr(std::vector<mu2e::TrackEvent> trackEvents, float lh_maxr_min_cut, float lh_maxr_max_cut)
{

  //  std::cout << "in pass maxr" << std::endl;
  
  //debugPrintVectorVec(trackEvents, "trackEvents");

  std::vector<mu2e::TrackEvent> _trackEvents = {};

  
  for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
    {

      // if (trackEvents.at(trackEvent).get_event_num() == 161916 || trackEvents.at(trackEvent).get_event_num() == 93561 || trackEvents.at(trackEvent).get_event_num() == 217055 || trackEvents.at(track[...]
      // std::cout << "Event " << trackEvents.at(trackEvent).get_event_num() << "\tsubrun: " << trackEvents.at(trackEvent).get_event_subrun() << "\t has d0 = " << trackEvents.at(trackEvent).get_loophe[...]

      
      //  if (trackEvents.at(trackEvent).get_event_num() == 100113 && trackEvents.at(trackEvent).get_event_num() == 73283)
      //std::cout << "Event 100113 here 3" << std::endl;
      
      if (trackEvents.at(trackEvent).get_loophelix_maxr() > lh_maxr_min_cut && trackEvents.at(trackEvent).get_loophelix_maxr() < lh_maxr_max_cut)
	_trackEvents.push_back(trackEvents.at(trackEvent));
    }
  //  std::cout << "after pass maxr" << std::endl;
  return _trackEvents;

}

std::vector<mu2e::TrackEvent> tracks_pass_momR(std::vector<mu2e::TrackEvent> trackEvents)
{

  //std::cout << "in pass momR" << std::endl;
  
  //debugPrintVectorVec(trackEvents, "trackEvents");

  std::vector<mu2e::TrackEvent> _trackEvents = {};
  
  for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
    {

      //  if (trackEvents.at(trackEvent).get_event_num() == 100113 && trackEvents.at(trackEvent).get_event_num() == 73283)
      //std::cout << "Event 100113 here 4" << std::endl;

      
      if (trackEvents.at(trackEvent).get_trkfit_mom().R() > 100 && trackEvents.at(trackEvent).get_trkfit_mom().R() < 110)
	_trackEvents.push_back(trackEvents.at(trackEvent));

    }

  //std::cout << "after pass momR" << std::endl;
  return _trackEvents;

}

std::vector<mu2e::TrackEvent> tracks_pass_signal_momR(std::vector<mu2e::TrackEvent> trackEvents)
{
  //debugPrintVectorVec(trackEvents, "trackEvents");
  std::vector<mu2e::TrackEvent> _trackEvents = {};

  //std::cout << "at pass signal momR" << std::endl;
  
  for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
    if (trackEvents.at(trackEvent).get_trkfit_mom().R() > 103.6 && trackEvents.at(trackEvent).get_trkfit_mom().R() < 104.9)
      _trackEvents.push_back(trackEvents.at(trackEvent));

  //std::cout << "after pass signal momR" << std::endl;
  
  return _trackEvents;
  
}

std::vector<mu2e::TrackEvent> tracks_pass_d0(std::vector<mu2e::TrackEvent> trackEvents, float d0_cut)
{

  //debugPrintVectorVec(trackEvents, "trackEvents");
  
  // std::cout << "in pass d0" << std::endl;
  
  std::vector<mu2e::TrackEvent> _trackEvents = {};

  for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
    {
      //  if (trackEvents.at(trackEvent).get_event_num() == 161916 || trackEvents.at(trackEvent).get_event_num() == 93561 || trackEvents.at(trackEvent).get_event_num() == 217055 || trackEvents.at(trac[...]
      //std::cout << "Event " << trackEvents.at(trackEvent).get_event_num() << "\tsubrun: " << trackEvents.at(trackEvent).get_event_subrun() << "\t has d0 = " << trackEvents.at(trackEvent).get_loophel[...]

      
      if (trackEvents.at(trackEvent).get_loophelix_d0() < d0_cut) 
      _trackEvents.push_back(trackEvents.at(trackEvent));
    }

  //  std::cout << "after pass d0" << std::endl;
  return _trackEvents;

}

std::vector<mu2e::TrackEvent> tracks_pass_tandip(std::vector<mu2e::TrackEvent> trackEvents, float tandip_min_cut, float tandip_max_cut)
{

  //std::cout << "in pass tandip" << std::endl;
  //debugPrintVectorVec(trackEvents, "trackEvents");
  
  std::vector<mu2e::TrackEvent> _trackEvents = {};
  
  for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
    {

      //  if (trackEvents.at(trackEvent).get_event_num() == 161916 || trackEvents.at(trackEvent).get_event_num() == 93561 || trackEvents.at(trackEvent).get_event_num() == 217055 || trackEvents.at(trac[...]
      //std::cout << "Event " << trackEvents.at(trackEvent).get_event_num() << "\tsubrun: " << trackEvents.at(trackEvent).get_event_subrun() << "\t has d0 = " << trackEvents.at(trackEvent).get_loophel[...]

      
      //  if (trackEvents.at(trackEvent).get_event_num() == 100113 && trackEvents.at(trackEvent).get_event_num() == 73283)
      //std::cout << "Event 100113 here 6" << std::endl;
      if (trackEvents.at(trackEvent).get_loophelix_tanDip()> tandip_min_cut && trackEvents.at(trackEvent).get_loophelix_tanDip() < tandip_max_cut)
      _trackEvents.push_back(trackEvents.at(trackEvent));
    }

  //  std::cout << "after pass tandip" << std::endl;
  return _trackEvents;
  
}

std::vector<mu2e::TrackEvent> tracks_pass_trkqual(std::vector<mu2e::TrackEvent> trackEvents, float trkqual_cut)
{

  
  //std::cout << "in pass trkqual" << std::endl;
  //debugPrintVectorVec(trackEvents, "trackEvents");

  std::vector<mu2e::TrackEvent> _trackEvents = {};

  for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
    {

      //  if (trackEvents.at(trackEvent).get_event_num() == 161916 || trackEvents.at(trackEvent).get_event_num() == 93561 || trackEvents.at(trackEvent).get_event_num() == 217055 || trackEvents.at(trac[...]
      //std::cout << "Event " << trackEvents.at(trackEvent).get_event_num() << "\tsubrun: " << trackEvents.at(trackEvent).get_event_subrun() << "\t has d0 = " << trackEvents.at(trackEvent).get_trkqual[...]

      //      if (trackEvents.at(trackEvent).get_event_num() == 100113 && trackEvents.at(trackEvent).get_event_num() == 73283)
      //std::cout << "Event 100113 here 7" << std::endl;
      if (trackEvents.at(trackEvent).get_trkqual() > trkqual_cut)
	_trackEvents.push_back(trackEvents.at(trackEvent));
    }

  //  std::cout << "after pass trkqual" << std::endl;
  return _trackEvents;

}

std::vector<mu2e::TrackEvent>  tracks_pass_calo_hit(std::vector<mu2e::TrackEvent> trackEvents)
{

  //std::cout << "in pass trk calo hit" << std::endl;
  //debugPrintVectorVec(trackEvents, "trackEvents");

  std::vector<mu2e::TrackEvent> _trackEvents = {};

  for (int trackEvent_index = 0; trackEvent_index < trackEvents.size(); trackEvent_index++)
    {
      float calo_E = trackEvents.at(trackEvent_index).get_calo_E();
      float trkfit_mom_R = trackEvents.at(trackEvent_index).get_trkfit_mom().R();

      //      if (trackEvents.at(trackEvent_index).get_event_num() == 100113 && trackEvents.at(trackEvent_index).get_event_num() == 73283)
      //std::cout << "Event 100113 here 8" << std::endl;

      
      if ( calo_E/trkfit_mom_R  > 0.00001)
	{
	  //	  if (trackEvents.at(trackEvent_index).get_event_num() == 100113 &&	trackEvents.at(trackEvent_index).get_event_num() == 73283)
	  //std::cout << "passing" << std::endl;
	_trackEvents.push_back(trackEvents.at(trackEvent_index));
	}

    }

  //  std::cout << "after pass trk calo hit" << std::endl;
  return _trackEvents;
      
  
}


std::vector<mu2e::TrackEvent>  tracks_pass_trkpid(std::vector<mu2e::TrackEvent> trackEvents, int requested_trkpid, float trkpid_cut)
{

  //std::cout << "in pass trkpid" << std::endl;
  //debugPrintVectorVec(trackEvents, "trackEvents");
  
  std::vector<mu2e::TrackEvent> _trackEvents = {};

  int trkpid_cut_ = trkpid_cut;

  
  if (trkpid_cut_ == 0)
    {
      
      for (int trackEvent_index = 0; trackEvent_index < trackEvents.size(); trackEvent_index++)
	{


	  //	  if (trackEvents.at(trackEvent_index).get_event_num() == 100113 && trackEvents.at(trackEvent_index).get_event_num() == 73283)
	  //std::cout << "Event 100113 here 9" << std::endl;
	  
	  int trkpid = trackEvents.at(trackEvent_index).get_trkpid();


	  //      std::cout << "track child pdg = " << trackEvents.at(trackEvent_index).get_sim_pdg_child() << std::endl;
	  
	  bool hasTrkPID = false;
	  
	  //for (int i = 0; i < trkpid.size(); i++)
	  //	{

	  //int event_num = trackEvents.at(trackEvent_index).get_event_num();
	  
	  //	  if (event_num == 25833 || event_num == 78889 || event_num == 40152 || event_num == 4457 || event_num == 4846 || event_num == 37501 || event_num == 10372 || event_num == 48098 || event_num == 8[...]
	  //{
	  //  std::cout << "track with event num " << trackEvents.at(trackEvent_index).get_event_num() << " and subrun " << trackEvents.at(trackEvent_index).get_event_subrun() << " has parent:\t" << trackEve[...]
	  //}
	  
	  if (trkpid == requested_trkpid)// && trkpid.at(i) == trackEvents.at(trackEvent_index).get_sim_pdg_child())
	    {
	      hasTrkPID = true;
	    }
	  
	  if (hasTrkPID == true)
	    {
	      _trackEvents.push_back(trackEvents.at(trackEvent_index));
	    }

	}
    }

  else
    {
      for (int trackEvent_index = 0; trackEvent_index < trackEvents.size(); trackEvent_index++)
        {
	  _trackEvents.push_back(trackEvents.at(trackEvent_index));
	}
    }

  //  std::cout << "after trkpid" << std::endl;
  return _trackEvents;

}

	      
std::vector<mu2e::TrackEvent> pass_event_track_parent(std::vector<mu2e::TrackEvent> trackEvents, int requested_pdg)
{
  //debugPrintVectorVec(trackEvents, "trackEvents");
  std::vector<mu2e::TrackEvent> _trackEvents;
  
  for (int i = 0; i < trackEvents.size(); i++)
    {
      
      if (trackEvents.at(i).get_trk_pdg() == requested_pdg)
	_trackEvents.push_back(trackEvents.at(i));
    }
  return  _trackEvents;

}

std::vector<mu2e::TrackEvent> is_electron_track_fit(std::vector<mu2e::TrackEvent> trackEvents)
{
  //debugPrintVectorVec(trackEvents, "trackEvents");
  std::vector<mu2e::TrackEvent> _trackEvents;

  for (int i = 0; i < trackEvents.size(); i++)
    {

      if (trackEvents.at(i).get_trk_pdg() == 11)
        _trackEvents.push_back(trackEvents.at(i));
    }

  return  _trackEvents;

}

// CRV timing cut. Done with threshold of 8 PEs. Other scripts are used to change the threshold. Not included here. 
std::vector<mu2e::TrackEvent>  tracks_pass_crv(std::vector<mu2e::TrackEvent> trackEvents)
{

  //debugPrintVectorVec(trackEvents, "trackEvents");
  std::vector<mu2e::TrackEvent> _trackEvents;
  
  // where do we place the cut on the beamflash... ? that's related to reducing deadtime. maybe we keep it out of single conversion electron analysis for now...
  
  for (int track = 0; track < trackEvents.size(); track++)
    {
      bool passCRV = true; // is not vetoed
      
      mu2e::TrackEvent trackEvent = trackEvents.at(track);
      std::vector<mu2e::CrvHitInfoReco> crvcoincs = trackEvent.get_CrvHitInfoReco();
      //debugPrintVectorVec(crvcoincs, "crvcoincs");
      // crv timing cut depicted in slides at: 
      float t_window_low = 100; //ns, to be optimized later to minimize deadtime and unvetoed rate
      float t_window_high = 100; //ns,
      for (int i = 0; i < crvcoincs.size(); i++)
	{
	  mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(i);
	  if (trackEvent.get_trkfit_time() > crvcoinc.timeStart - t_window_low  && trackEvent.get_trkfit_time() < crvcoinc.timeEnd + t_window_high)
	  //	  if (TMath::Abs(trackEvent.get_trkfit_time() - crvcoinc.time)<150)
	    passCRV = false;
	}

      
      if (passCRV == true)
	{
	  std::cout << "========================================================================" << std::endl;
	  std::cout << "track event: " << trackEvent.get_event_num() << "\tsubrun: " << trackEvent.get_event_subrun() << "\tp: " << trackEvent.get_trkfit_mom().R() << std::endl;
	  _trackEvents.push_back(trackEvent);
	  std::cout << "here" << std::endl;
	}
	  
    }

  return _trackEvents;
}
