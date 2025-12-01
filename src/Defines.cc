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



std::vector<mu2e::TrackEvent> makeTrackEvent(std::vector<std::vector<mu2e::SimInfo>> trkmcsim, std::vector<std::vector<mu2e::SurfaceStepInfo>> trksegsmc,std::vector<std::vector<mu2e::TrkSegInfo>> trkSegsInfo, std::vector<std::vector<mu2e::LoopHelixInfo>> loopHelixInfo, ROOT::VecOps::RVec<Int_t> nhits, ROOT::VecOps::RVec<Int_t> nactive, ROOT::VecOps::RVec<Float_t> trkqual, ROOT::VecOps::RVec<Int_t> trk_status, int event_num, int event_run, int event_subrun, ROOT::VecOps::RVec<Int_t> track_pdg, int sectorNumber, ROOT::VecOps::RVec<Float_t> track_fitcon, ROOT::VecOps::RVec<Int_t> track_nmatactive, ROOT::VecOps::RVec<Int_t> track_nnullambig,ROOT::VecOps::RVec<Float_t> calo_edep, ROOT::VecOps::RVec<Float_t> calo_dt)
{


  bool debug = false;
  gErrorIgnoreLevel = kError;
  
  // reserve a size for track events that is the size of the number of tracks. There will be f \
  ewer.                                                                                                                                          
  std::vector<mu2e::TrackEvent> trackEvents;
  trackEvents.reserve(trkSegsInfo.size());
  
  if (debug) { std::cout << "Defines #1" << std::endl;}

  // check they are the same size                                                              
  if (!(trkmcsim.size() == trkSegsInfo.size() && trkmcsim.size() == loopHelixInfo.size() && trkmcsim.size() == trksegsmc.size()))
    return trackEvents;
   
  bool is_upstream = false;
  int num_eminus_track = 0;

  for (int i = 0; i < track_pdg.size(); i++)
    {
      if (track_pdg.at(i)==11)
	num_eminus_track++;
    }
  
  if (num_eminus_track != 1)
    return trackEvents;

  for (int track = 0; track < trkSegsInfo.size(); track++)
    {
      
      if (trkSegsInfo.size() <= track || loopHelixInfo.size() <= track) {
	std::cerr << "Vector size mismatch!" << std::endl;
	continue;
      }
      
      
      int trk_pdg = track_pdg.at(track); // pdg of trkfit hypothesis 
      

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
	  float trk_p_ent = -99;
	  float t1 = -999;
	  
	  std::vector<mu2e::SurfaceStepInfo> trksegmc(trksegsmc.at(track));
	  
	  float t0err = 999;
	  float t0err1 = 999;
	  float t0err2 = 999;
	  float mc_p_exit = -99;
	  float mc_p_ent = -99;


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
		      
		      trackEvent.set_hit_count(nhits.at(track));
		      trackEvent.set_trk_mom_center(trkSeg.mom.R());
		      t1 = trkSeg.time;
		    }
		  else if (trkSeg.sid == 2)
		    {
		      t0err2 = loopHelix.t0err;
		      atEnd = true;
		      trackEvent.set_trk_mom_exit(trkSeg.mom.R());
		    }
		}
	      
	    }
	  
	  
	  
	  if (debug) { std::cout << "Defines #8" << std::endl;}


	  for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
	    {
	      
	      mu2e::SimInfo parent = findPrimaryParent(trkmcsim.at(track));
	      mu2e::SimInfo trackParent = findTrackParent(trkmcsim.at(track),false); // temporarily using max nh its to find track parent. Occasionally track has \                                                                      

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
		  
		  trackEvent.set_trk_nmatactive0(track_nmatactive.at(track));
		  trackEvent.set_trk_fitcon(track_fitcon.at(track));
		  
		  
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
		  trackEvent.set_trkfit_time(t1);
		  trackEvent.set_trkfit_momerr(trkSeg.momerr);
		  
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
		  trackEvent.set_loophelix_t0err(t0err);
		  
		  if (debug) { std::cout << "Defines #14" << std::endl;}
		  trackEvents.emplace_back(std::move(trackEvent));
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
        

  std::sort(genealogy.begin(), genealogy.end(), [](const mu2e::SimInfo particle_a , const mu2e::SimInfo particle_b) {
    return particle_a.mom.R() > particle_b.mom.R();
  });

  //if (particles_rank_neg1.size() > 0)
  //return particles_rank_neg1.at(0);
  //else
  return genealogy.at(0);
}

 

std::vector<mu2e::TrackEvent> tracks_pass_upstream(std::vector<mu2e::TrackEvent> trackEvents)
{

  //debugPrintVectorVec(trackEvents, "trackEvents");

  std::vector<mu2e::TrackEvent> _trackEvents = {};

  for (int trackEvent = 0; trackEvent < trackEvents.size(); trackEvent++)
    {

      if(trackEvents.at(trackEvent).get_upstream() > -1)
	_trackEvents.push_back(trackEvents.at(trackEvent));
    }


  return _trackEvents;
}



std::vector<mu2e::TrackEvent>  tracks_pass_trkpid(std::vector<mu2e::TrackEvent> trackEvents, int requested_trkpid, float trkpid_cut)
{

  //debugPrintVectorVec(trackEvents, "trackEvents");
  
  std::vector<mu2e::TrackEvent> _trackEvents = {};

  int trkpid_cut_ = trkpid_cut;

  
  if (trkpid_cut_ == 0)
    {
      
      for (int trackEvent_index = 0; trackEvent_index < trackEvents.size(); trackEvent_index++)
	{
	  
	  int trkpid = trackEvents.at(trackEvent_index).get_trkpid();

	  bool hasTrkPID = false;
	  
	  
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


  return _trackEvents;

}

	      
