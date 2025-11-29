
/*
  
 */

#include <vector>
#include "EventWideTruthPDG_Plane.hh"
#include <algorithm>
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TTreeReaderArray.h"
#include "ROOT/RVec.hxx"
#include "TBranch.h"
#include <iostream>
#include <nlohmann/json.hpp>
#include <ctime>
#include <iomanip>
#include <fstream>
using namespace mu2e;
using nlohmann::json;

EventWideTruthPDG_Plane::EventWideTruthPDG_Plane(std::shared_ptr<ROOT::RDF::RNode> rootdf, std::string track_Type, std::string selection, std::string crvTimeSelection)  {


   int crvTimeCut = -1;
  if (crvTimeSelection=="dt150")
    crvTimeCut = 2;
  else
    crvTimeCut = 0;


  crvTimeCut=2;
  
  std::cout << "CRVTIMECUT = " << std::to_string(crvTimeCut) << std::endl;
  
  gErrorIgnoreLevel = kError;
  
  // initial RNode
  df_root=rootdf;

  float nactive_cut=-1;
  float demfit_t0_min_cut=-999;
  float demfit_t0_max_cut=-999;
  float lh_maxr_min_cut=-999;
  float lh_maxr_max_cut=-999;
  float d0_cut=-999;
  float tandip_min_cut=-999;
  float tandip_max_cut=-999;
  float trkqual_cut=-999;
  float trkpid_cut=-1;
  float t0err_cut=9999;
  float sig_mom_cut=-1;
  float ext_mom_cut=-1;
  float upstream_cut=-1;
  float mc_p_diff_cut=-1;
  float goodmomres_cut=-1;
  
  // I'm not great with json, was trained with complex yaml structures
  std::string jsonName = "../cuts/" + selection + ".json"; // so now filaname is standard.json for standard selection

  std::ifstream i(jsonName.c_str());
  json j = json::parse(i);

  for (auto it = j.begin(); it != j.end(); it++)
    {
      std::string selection_cut = j.at("selection");
      if (selection_cut == selection)
	{
	  //	  upstream_cut = j.at("cut_upstream");
          sig_mom_cut = j.at("cut_sig_mom");
          ext_mom_cut = j.at("cut_ext_mom");
          nactive_cut = j.at("cut_nactive");
          demfit_t0_min_cut = j.at("cut_demfit_t0_min");
          demfit_t0_max_cut = j.at("cut_demfit_t0_max");
	  lh_maxr_min_cut = j.at("cut_lh_maxr_min");
          lh_maxr_max_cut = j.at("cut_lh_maxr_max");
          d0_cut = j.at("cut_d0");
          t0err_cut = j.at("cut_t0err");
          tandip_min_cut = j.at("cut_min_tandip");
          tandip_max_cut = j.at("cut_max_tandip");
          trkqual_cut = j.at("cut_trkqual");
          trkpid_cut = j.at("cut_trkpid");
          upstream_cut = j.at("cut_upstream");
          mc_p_diff_cut = j.at("cut_mc_momentum_front_end_diff");
          goodmomres_cut = j.at("cut_goodmomres");
	}
    }

  std::cout << "nactive cut = " << nactive_cut << std::endl;
  std::cout << "demfit t0 min cut = " << demfit_t0_min_cut << std::endl;
  std::cout << "demfit t0 max cut = " << demfit_t0_max_cut << std::endl;
  std::cout << "lh_maxr min cut = " << lh_maxr_min_cut << std::endl;
  std::cout << "lh_maxr max cut = " << lh_maxr_max_cut << std::endl;
  std::cout << "d0 cut = " << d0_cut << std::endl;
  std::cout << "t0err cut = " << t0err_cut << std::endl;
  std::cout << "tandip min cut = " << tandip_min_cut << std::endl;
  std::cout << "tandip max cut = " << tandip_max_cut << std::endl;
  std::cout << "goodmomres cut = " << goodmomres_cut << std::endl;
  std::cout << "mc_p_diff_cut = " << mc_p_diff_cut << std::endl;
  std::cout << "trkqual cut = " << trkqual_cut << std::endl;
  std::cout << "trkpid cut = " << trkpid_cut << std::endl;
  std::cout << "upstream cut = " << upstream_cut << std::endl;
  std::cout << "sig mom cut = " << sig_mom_cut << std::endl;
  std::cout << "ext mom cut = " << ext_mom_cut << std::endl;
  
  // node for custom cuts
  df_cuts=std::make_shared<ROOT::RDF::RNode>((*df_root)
					     .Define("nactive_cut", [nactive_cut] { return nactive_cut;})
                                             .Define("demfit_t0_min_cut", [demfit_t0_min_cut] { return demfit_t0_min_cut; })
                                             .Define("demfit_t0_max_cut", [demfit_t0_max_cut] { return demfit_t0_max_cut; })
                                             .Define("lh_maxr_min_cut", [lh_maxr_min_cut] { return lh_maxr_min_cut; })
                                             .Define("lh_maxr_max_cut", [lh_maxr_max_cut] { return lh_maxr_max_cut; })
                                             .Define("d0_cut",[d0_cut] {return d0_cut;})
                                             .Define("t0err_cut",[t0err_cut] { return t0err_cut;})
                                             .Define("tandip_min_cut",[tandip_min_cut] {return tandip_min_cut;})
                                             .Define("tandip_max_cut",[tandip_max_cut] {return tandip_max_cut;})
                                             .Define("trkqual_cut",[trkqual_cut] {return trkqual_cut;})
					     .Define("trkpid_cut",[trkpid_cut] {return trkpid_cut;})
                                             .Define("crvTimeCut",[crvTimeCut] {return crvTimeCut;})
                                             .Define("sig_mom_cut",[sig_mom_cut] {return sig_mom_cut;})
                                             .Define("ext_mom_cut",[ext_mom_cut] {return ext_mom_cut;})
                                             .Define("upstream_cut",[upstream_cut] {return upstream_cut;})
                                             .Define("mc_p_diff_cut",[mc_p_diff_cut] { return mc_p_diff_cut;})
                                             .Define("goodmomres_cut",[goodmomres_cut] { return goodmomres_cut;})
                                             );

  std::cout << "A" << std::endl;
  
  // goodRunSubrun
  // if you have a file of some subset of the dataset you want to look at (event numbers and subrun numbers), you can provide a text file (in my case, a file with a random selection of 90% of singal events not used in training of TrkPID) and create vectors of those event and subrun numbers to skip over when looking over. If you are OK looking at the first 90% instead, use dRange in truthPDGEventWide.cc. Right now, code is commented such that all events are run over. 
 
  //  std::ifstream file("/Users/natalie/mu2e_MDC2020au/cosmicRate/trkana_files/event_subrun_corsika_last90.txt");
  
  //  std::vector<int> event_num = {};
  //std::vector<int> event_subrun = {};
  //int num, subrun;

  /*
  while (file >> num >> subrun) {
    event_num.push_back(num);
    event_subrun.push_back(subrun);
  }
  file.close();
  */
  

  // track_pid is the "requested" trk_pid you want to look at in your analysis. Right now this is configured to look at one only, i.e. electrons or muons, but this could be changed.
  int track_pid = -1;
  
  if(track_Type=="muon")
    track_pid = 13;
  else if (track_Type=="electron")
    track_pid = 11;

  // add to df_cuts 
  df_cuts=std::make_shared<ROOT::RDF::RNode>((*df_cuts)
						    .Define("requested_trkpid", [track_pid] { return track_pid; })
					     //						    .Define("event_num",[event_num] { return event_num;})
					     //		    .Define("event_subrun",[event_subrun] { return event_subrun;})
						    );

  std::cout << "B" << std::endl;
  
  // demfit, demlh, and demmcsim are already branches in the ntuple
  // create a branch for each event that stores a vector of the trkqual of the various tracks in the event and another for the pdg of the tracks (the pdg of the track fit hypothesis) in the event. TrackEvents are generated, collecting all the event level information into one TrackEvent object. Some cuts are applied within the makeEventTruthPDG method to remove tracks that aren't downstream electron fits and aren't downstream tracks. After that is complete, a filter is applied that the event contains at least one track surviving the cuts.
  df_event=std::make_shared<ROOT::RDF::RNode>((*df_cuts)
					      .Define("w",[]()->float{
                                                return 1.0;},{})
					      .Define("event_number",[]() { static int current_event = 0; return current_event++; })
					      .Define("tracksEvent",[](const std::vector<std::vector<mu2e::SimInfo>>&  trkmcsim, const std::vector<std::vector<mu2e::SurfaceStepInfo>>& trksegsmc,const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo, const std::vector<std::vector<mu2e::LoopHelixInfo>>& loopHelixInfo, const ROOT::VecOps::RVec<Int_t>& nhits, const ROOT::VecOps::RVec<Int_t>& nactive, const ROOT::VecOps::RVec<Float_t>& trkqual, const ROOT::VecOps::RVec<Int_t>& trk_status, int event_num, int event_run, int event_subrun, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,const std::vector<mu2e::CrvHitInfoMC>& crvcoincsmc, const ROOT::VecOps::RVec<Int_t>& track_pdg, int sectorNumber, const ROOT::VecOps::RVec<Float_t>& track_fitcon, const ROOT::VecOps::RVec<Int_t>& track_nmatactive, const ROOT::VecOps::RVec<Int_t>& track_nnullambig,const ROOT::VecOps::RVec<Float_t>& calo_edep, const ROOT::VecOps::RVec<Float_t>& calo_dt,const ROOT::VecOps::RVec<Float_t>& plane_primary_x, const ROOT::VecOps::RVec<Float_t>& plane_primary_y, const ROOT::VecOps::RVec<Float_t>& plane_primary_z, const ROOT::VecOps::RVec<Float_t>& plane_pos_x, const ROOT::VecOps::RVec<Float_t>& plane_pos_y, const ROOT::VecOps::RVec<Float_t>&  plane_pos_z)->std::vector<mu2e::TrackEvent> {

						  // taken from Defines.cc

						  bool debug = false;
						  gErrorIgnoreLevel = kError;
						  
						  // reserve a size for track events that is the size of the number of tracks. There will be fewer. 
						  std::vector<mu2e::TrackEvent> trackEvents;
						  trackEvents.reserve(trkSegsInfo.size());
						  
						  if (debug) { std::cout << "Defines #1" << std::endl;}
						  
						  bool same_size = true;
						  
						  // check they are the same size
						  if (trkmcsim.size() == trkSegsInfo.size() && trkmcsim.size() == loopHelixInfo.size() && trkmcsim.size() == trksegsmc.size())
						    same_size = true;
						  else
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
						  
						  
						  // label track as upstream if there are multiple tracks so it is excluded during that cut
						  
						  for (int track = 0; track < trkSegsInfo.size(); track++)
						    {

						      if (trkSegsInfo.size() <= track || loopHelixInfo.size() <= track) {
							std::cerr << "Vector size mismatch!" << std::endl;
							continue;
						      }

						      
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
							  float t1 = -999;
							  
							  std::vector<mu2e::SurfaceStepInfo> trksegmc(trksegsmc.at(track));

							  bool UpstreamMCZ = false;
							  bool UpstreamRecoZ = false;

							  bool UpstreamTrackerOnlyMCZ = false;
                                                          bool UpstreamTrackerOnlyRecoZ = false;


							  // this is wrong for MC since we don't know which mc_index belongs to ttruth particle corresponding to track. 
							  for (int mc_index = 0; mc_index < trksegmc.size(); mc_index++)
							    {
							      //							      if (trksegmc.at(mc_index).mom.Z() < 0)
							      //{
							      //  UpstreamMCZ = true;
							      //	}
							      if (trksegmc.at(mc_index).sid == 0)
								{
								  MCatEntrance = true;
								  trackEvent.set_mc_mom_entrance(trksegmc.at(mc_index).mom.R());

								  if (trksegmc.at(mc_index).mom.Z() < 0)
								    {
								      UpstreamTrackerOnlyMCZ = true;
								    }
								}
							      else if (trksegmc.at(mc_index).sid == 1)
								{
								  MCatCenter = true;
								  if (trksegmc.at(mc_index).mom.Z() < 0)
								    {
								      UpstreamTrackerOnlyMCZ = true;
								    }
								}
							      else if (trksegmc.at(mc_index).sid == 2)
								{
								  MCatExit = true;
								  if (trksegmc.at(mc_index).mom.Z() < 0)
								    {
								      UpstreamTrackerOnlyMCZ = true;
								    }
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

							      if (trkSeg.mom.Z() < 0)
								{
								  UpstreamRecoZ = true;
								}
							      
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
								      if (trkSeg.mom.Z() < 0)
									{
									  UpstreamTrackerOnlyRecoZ = true;
									}
								    }
								  else if (trkSeg.sid == 1)
								    {
								      if (trkSeg.mom.Z() < 0)
									{
									  UpstreamTrackerOnlyRecoZ = true;
									}
								      t0err = loopHelix.t0err;
								      atCenter = true;
								      
								      trackEvent.set_hit_count(nhits.at(track));
								      trackEvent.set_trk_mom_center(trkSeg.mom.R());
								      t1 = trkSeg.time;
								    }
								  else if (trkSeg.sid == 2)
								    {
								      if (trkSeg.mom.Z() < 0)
									{
									  UpstreamTrackerOnlyRecoZ = true;
									}
								      t0err2 = loopHelix.t0err;
								      atEnd = true;
								      trackEvent.set_trk_mom_exit(trkSeg.mom.R());
								    }
								}
							      
							    }
							     
											   
							  
							  if (debug) { std::cout << "Defines #8" << std::endl;}
							  
							  //if (atEntrance == true && atCenter == true && MCatEntrance == true)
							  //{
							      
							  for (int track_seg_num = 0; track_seg_num < trkSegInfo.size(); track_seg_num++)
							    {
								  
							      mu2e::SimInfo parent = findPrimaryParent(trkmcsim.at(track));
								  mu2e::SimInfo trackParent = findTrackParent(trkmcsim.at(track),false); // temporarily using max nh its to find track parent. Occasionally track has \

								  if (trackParent.mom.Z() < 0)
								    {
								      UpstreamMCZ = true;
								    }
								  else
								    {
								      UpstreamMCZ = false;
								    }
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

								       if (UpstreamRecoZ == true)
									 trackEvent.set_UpstreamRecoZ(0);
								       else
									 trackEvent.set_UpstreamRecoZ(-2);

								       if (UpstreamMCZ == true)
                                                                         trackEvent.set_UpstreamMCZ(0);
                                                                       else
                                                                         trackEvent.set_UpstreamMCZ(-2);

								       if (UpstreamTrackerOnlyRecoZ == true)
                                                                         trackEvent.set_UpstreamTrackerOnlyRecoZ(0);
                                                                       else
                                                                         trackEvent.set_UpstreamTrackerOnlyRecoZ(-2);

                                                                       if (UpstreamTrackerOnlyMCZ == true)
                                                                         trackEvent.set_UpstreamTrackerOnlyMCZ(0);
                                                                       else
                                                                         trackEvent.set_UpstreamTrackerOnlyMCZ(-2);

								       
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
								       trackEvent.set_trkfit_time(t1);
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
						      
						  
						  //return makeEventTruthPDG_Plane(trkmcsim, trksegsmc,trksegs, trksegpars_lh, nhits, nactive, trkqual, trk_status, event_num, event_run, event_subrun, crvcoincs, crvcoincsmc, track_pdg, sectorNumber, track_fitcon, track_nmatactive, track_nnullambig, calo_edep, calo_dt, plane_primary_x, plane_primary_y, plane_primary_z, plane_pos_x, plane_pos_y, plane_pos_z);

						}, {"trkmcsim","trksegsmc","trksegs","trksegpars_lh","trk.nhits","trk.nactive","trkqual.result","trk.status","event","run","subrun","crvcoincs","crvcoincsmc","trk.pdg","crvsummarymc.sectorNumber","trk.fitcon","trk.nmatactive","trk.nnullambig","trkcalohit.edep","trkcalohit.dt","crvcoincsmcplane.primary.fCoordinates.fX","crvcoincsmcplane.primary.fCoordinates.fY","crvcoincsmcplane.primary.fCoordinates.fZ","crvcoincsmcplane.pos.fCoordinates.fX","crvcoincsmcplane.pos.fCoordinates.fY","crvcoincsmcplane.pos.fCoordinates.fZ"})
					      
					      .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() > 0; },{"tracksEvent"},{"passEntrance_And_EMinusFit"}) // break up makeEventTruthPDG if desired to have upstream and EminusFit and pass through tracker entrance checks be separate methods in Definces.cc called in separate nodes in this file
					      );
  std::cout << "C" << std::endl;
  
  // A printout statement is made to indicate how many events have been processed. Sometimes this stops after a certain amount
  df_event->Foreach([](int event_number){
    if (event_number % 100000 == 0)
      std::cout << "Processing event: " << event_number << std::endl; },{"event_number"});

  std::cout << "D" << std::endl;

  // this is to use if you want to select a random portion of events to go over specified by their run number and subrun numbers


  /*
  df_goodRunSubrun=std::make_shared<ROOT::RDF::RNode>((*df_event)
						      .Define("tracksEvent_pass_goodRunSubrun",[](std::vector<mu2e::TrackEvent> tracksEvent, std::vector<int> event_num, std::vector<int> event_subrun)->std::vector<mu2e::TrackEvent> { return tracks_bad_runSubrun(tracksEvent,event_num,event_subrun);},{"tracksEvent","event_num","event_subrun"})
						      .Filter([](std::vector<mu2e::TrackEvent> tracksEvent)->bool { return tracksEvent.size() > 0; },{"tracksEvent_pass_goodRunSubrun"},{"pass_goodRunSubrun"})
						      );
  */
  

  // The trackEvents previously defined are passed to a method that checks if the number of nactive hits in the trackEvents exceeds the cut value. It tosses any trackEvents that don't satisfy the requirement. After, a filter is applied to the vector of trackEvents, checking it contains at least one trackEvent

  // trkqual

  df_pass_upstream=std::make_shared<ROOT::RDF::RNode>((*df_event)
                                                      .Define("tracksEvent_pass_upstream",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->std::vector<mu2e::TrackEvent> {
							  //							  std::cout << "#2" << std::endl;
                                                          return tracks_pass_upstream(tracksEvent); },{"tracksEvent"})
                                                      .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool {
                                                        //std::cout << "#3" << std::endl;
                                                        return tracksEvent.size() > 0; },{"tracksEvent_pass_upstream"},{"pass_upstream"})
                                                      );

  std::cout << "E" << std::endl;
  
  df_pass_trkpid=std::make_shared<ROOT::RDF::RNode>((*df_pass_upstream)
                                                    .Define("tracksEvent_pass_trkpid",[](const std::vector<mu2e::TrackEvent>& tracksEvent, int requested_trkpid, float trkpid_cut)->std::vector<mu2e::TrackEvent> {
                                                        //std::cout << "#4" << std::endl;
                                                        return tracks_pass_trkpid(tracksEvent,requested_trkpid,trkpid_cut);
                                                      },{"tracksEvent_pass_upstream","requested_trkpid","trkpid_cut"})
						    .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool {
						      //std::cout << "#5" << std::endl;
						      
						      return tracksEvent.size() == 1;},{"tracksEvent_pass_trkpid"},{"pass_trkpid"}) // require there be only one track in the event for now so that the trackTree created later is an event level \
 tree. Otherwise, you'd have to directly analyze the tree outputted by this, containing tracksEvent_pass_trkpid.         
                                                    );

  std::cout << "F" << std::endl;

  df_var_defn=std::make_shared<ROOT::RDF::RNode>((*df_pass_trkpid)
                                                 .Define("trkfit_mom_R",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float {
						   //                                                   std::cout << "#6" << std::endl;
                                                   return tracksEvent.at(0).get_trkfit_mom().R(); },{"tracksEvent_pass_trkpid"})
                                                 .Define("trkfit_momerr",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float {
                                                   //std::cout << "#7" << std::endl;
                                                   return tracksEvent.at(0).get_trkfit_momerr(); },{"tracksEvent_pass_trkpid"})
                                                 .Define("trkfit_time",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_trkfit_time(); },{"tracksEvent_pass_trkpid"})
						 .Define("t0err",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float {
						   //						   if ((tracksEvent.at(0).get_loophelix_t0err() > 4.8 && tracksEvent.at(0).get_loophelix_t0err() < 5.0) || (tracksEvent.at(0).get_loophelix_t0err() > 1000000))
						   //					     std::cout << "Event = " << tracksEvent.at(0).get_event_num() << "\tsubrun = " << tracksEvent.at(0).get_event_subrun() << "\tt0err = " << tracksEvent.at(0).get_loophelix_t0err() << std::endl;
						   
						   return tracksEvent.at(0).get_loophelix_t0err(); },{"tracksEvent_pass_trkpid"})
                                                 .Define("nactive",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->int { return tracksEvent.at(0).get_nactive0(); },{"tracksEvent_pass_trkpid"})
						 .Define("nhits",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->int { return tracksEvent.at(0).get_nhits0(); },{"tracksEvent_pass_trkpid"})                     
						 .Define("nnullambig",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->int { return tracksEvent.at(0).get_trk_nnullambig0(); },{"tracksEvent_pass_trkpid"})                                                
                                                 .Define("nmatactive",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->int { return tracksEvent.at(0).get_trk_nmatactive0(); },{"tracksEvent_pass_trkpid"})                                                 
                                                 .Define("lh_maxr",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_loophelix_maxr(); },{"tracksEvent_pass_trkpid"})
						 .Define("lh_d0",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_loophelix_d0(); },{"tracksEvent_pass_trkpid"})
                                                 .Define("lh_tandip",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_loophelix_tanDip(); },{"tracksEvent_pass_trkpid"})
                                                 .Define("trkquality",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_trkqual(); },{"tracksEvent_pass_trkpid"})
						 .Define("fitcon",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_trk_fitcon(); },{"tracksEvent_pass_trkpid"})                                                         
						 .Define("trk_status",[] (const std::vector<mu2e::TrackEvent>& tracksEvent)->int  { return tracksEvent.at(0).get_trk_status(); },{"tracksEvent_pass_trkpid"})
						 
                                                 .Define("mc_p_entrance",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_mc_mom_entrance(); },{"tracksEvent_pass_trkpid"})                                               
                                                 .Define("mc_p_exit",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_mc_mom_exit(); },{"tracksEvent_pass_trkpid"})                                                       
                                                 .Define("trk_p_entrance",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_trk_mom_entrance(); },{"tracksEvent_pass_trkpid"})
						 .Define("trk_p_center",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_trk_mom_center(); },{"tracksEvent_pass_trkpid"})
						 .Define("trk_p_exit",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_trk_mom_exit(); },{"tracksEvent_pass_trkpid"})
						 .Define("mc_p_difference",[](float mc_p_entrance, float mc_p_exit)->float { return (mc_p_entrance - mc_p_exit); },{"mc_p_entrance","mc_p_exit"})                                                
                                                 .Define("absmomres",[](float mc_p_entrance, float trk_p_entrance)->float { return TMath::Abs(mc_p_entrance - trk_p_entrance); },{"mc_p_entrance","trk_p_entrance"})
						 .Define("momres",[](float mc_p_entrance, float trk_p_entrance)->float { return mc_p_entrance - trk_p_entrance; },{"mc_p_entrance","trk_p_entrance"})
						 .Define("calo_E",[] (const std::vector<mu2e::TrackEvent>& tracksEvent)->float  { return tracksEvent.at(0).get_calo_E(); },{"tracksEvent_pass_trkpid"})
						 .Define("calo_dt",[] (const std::vector<mu2e::TrackEvent>& tracksEvent)->float  { return tracksEvent.at(0).get_calo_dt(); },{"tracksEvent_pass_trkpid"})
						 .Define("pdg_parent",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->int { return tracksEvent.at(0).get_sim_pdg_parent(); },{"tracksEvent_pass_trkpid"})
						 .Define("pdg_parent_mom",[]( const std::vector<mu2e::TrackEvent>& tracksEvent)->int {return tracksEvent.at(0).get_sim_pdg_parent_mom(); },{"tracksEvent_pass_trkpid"})
						 .Define("pdg_child",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->int {	return tracksEvent.at(0).get_sim_pdg_child(); },{"tracksEvent_pass_trkpid"})
						 .Define("event_num",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->int {	return tracksEvent.at(0).get_event_num(); },{"tracksEvent_pass_trkpid"})
						 .Define("event_subrun",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->int {   return tracksEvent.at(0).get_event_subrun(); },{"tracksEvent_pass_trkpid"})
						 .Define("calo_E_over_tracker_p",[] (float calo_E, float trkfit_mom_R)->float  {
						   if (calo_E/trkfit_mom_R < 0.00001)
						     return -1;
						   else
						     return calo_E/trkfit_mom_R; },{"calo_E","trkfit_mom_R"})
   
						 //						 .Define("crvcoincs",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->std::vector<mu2e::CrvHitInfoReco> { return tracksEvent.at(0).get_CrvHitInfoReco(); },{"tracksEvent_pass_trkpid"})
						 .Define("frac_active_hits",[](int nactive, int nhits)->float { return ((float) nactive) / ((float) nhits); },{"nactive","nhits"})
						 .Define("frac_hits_LHR_ambig",[](int nnullambig, int nhits)->float { return ((float) nnullambig) / ((float) nhits); },{"nnullambig","nhits"})
						 .Define("frac_hits_nmatactive",[](int nmatactive, int nhits)->float { return ((float) nmatactive) / ((float) nhits); },{"nmatactive","nhits"})
						 .Define("crvcoincs_reco",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->std::vector<mu2e::CrvHitInfoReco> { return tracksEvent.at(0).get_CrvHitInfoReco(); },{"tracksEvent_pass_trkpid"})
						 .Define("crvcoincs_mc",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->std::vector<mu2e::CrvHitInfoMC> { return tracksEvent.at(0).get_CrvHitInfoMC(); },{"tracksEvent_pass_trkpid"})
						 .Define("sector_number",[](int sector_number)->int { return sector_number; },{"crvsummarymc.sectorNumber"})
						 .Define("plane_primary_x",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_plane_primary_x(); },{"tracksEvent_pass_trkpid"})
						 .Define("plane_primary_y",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_plane_primary_y(); },{"tracksEvent_pass_trkpid"})
						 .Define("plane_primary_z",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_plane_primary_z(); },{"tracksEvent_pass_trkpid"})
						 
						 .Define("plane_pos_x",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_plane_pos_x(); },{"tracksEvent_pass_trkpid"})
                                                 .Define("plane_pos_y",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_plane_pos_y(); },{"tracksEvent_pass_trkpid"})
                                                 .Define("plane_pos_z",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->float { return tracksEvent.at(0).get_plane_pos_z(); },{"tracksEvent_pass_trkpid"})
						 .Define("UpstreamMCZ",[](const  std::vector<mu2e::TrackEvent>& tracksEvent)->int { return tracksEvent.at(0).get_UpstreamMCZ(); },{"tracksEvent_pass_trkpid"})
						 .Define("UpstreamRecoZ",[](const  std::vector<mu2e::TrackEvent>& tracksEvent)->int { return tracksEvent.at(0).get_UpstreamRecoZ(); },{"tracksEvent_pass_trkpid"})
						 .Define("UpstreamTrackerOnlyMCZ",[](const  std::vector<mu2e::TrackEvent>& tracksEvent)->int { return tracksEvent.at(0).get_UpstreamTrackerOnlyMCZ(); },{"tracksEvent_pass_trkpid"})
                                                 .Define("UpstreamTrackerOnlyRecoZ",[](const  std::vector<mu2e::TrackEvent>& tracksEvent)->int { return tracksEvent.at(0).get_UpstreamTrackerOnlyRecoZ(); },{"tracksEvent_pass_trkpid"})
						 .Define("cosmic_mom",[](const  std::vector<mu2e::TrackEvent>& tracksEvent)->int { return tracksEvent.at(0).get_sim_pdg_parent_mom(); },{"tracksEvent_pass_trkpid"})
						 );


  std::cout << "G" << std::endl;
  
  /*
  df_pass_pre_trkqual=std::make_shared<ROOT::RDF::RNode>((*df_var_defn)                                     
                                                         .Filter([](int trk_status, float mc_p_entrance, float mc_p_exit, float trk_p_entrance, float trk_p_center, float trk_p_exit, float mc_p_diff_cut, float goodmomres_cut)->bool {
							   if (trk_status > 0 && (mc_p_entrance - mc_p_exit) < mc_p_diff_cut && TMath::Abs(trk_p_entrance - mc_p_entrance) < goodmomres_cut)
							     return true;
							   else                                                                                                           return false; },{"trk_status","mc_p_entrance","mc_p_exit","trk_p_entrance","trk_p_center","trk_p_exit","mc_p_diff_cut","goodmomres_cut"},{"pass_pre_trkqual"})                            
                                                         );   
  
  */
  
  // N-1 plots
  df_Nmin1_trkqual=std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						      .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut, float t0err, float t0err_cut, int nactive, float nactive_cut, float d0,float d0_cut, float tandip, float tandip_min_cut, float tandip_max_cut, float lh_maxr,float lh_maxr_min_cut,float lh_maxr_max_cut, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,float trkfit_mom_R, float cut_ext_mom)->bool {
							bool passFirst = ((trkfit_time > demfit_t0_min_cut) &&(trkfit_time < demfit_t0_max_cut))&&(t0err < t0err_cut)&&(nactive > nactive_cut)&&(d0 < d0_cut)&&(((tandip > tandip_min_cut) && (tandip < tandip_max_cut)))&&((lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut));
							bool passMom = (cut_ext_mom < 0.5)&&(trkfit_mom_R > 85 && trkfit_mom_R < 200);
							return passFirst&&passMom;
							
						      },{"trkfit_time","demfit_t0_min_cut","demfit_t0_max_cut","trkquality","trkqual_cut","t0err","t0err_cut","nactive","nactive_cut","lh_d0","d0_cut","lh_tandip","tandip_min_cut","tandip_max_cut","lh_maxr","lh_maxr_min_cut","lh_maxr_max_cut","crvcoincs","tracksEvent_pass_trkpid","crvTimeCut","trkfit_mom_R","ext_mom_cut"})
						      );
  
  
  df_Nmin1_t0=std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						 .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut, float t0err, float t0err_cut, int nactive, float nactive_cut, float d0,float d0_cut, float tandip, float tandip_min_cut, float tandip_max_cut, float lh_maxr,float lh_maxr_min_cut,float lh_maxr_max_cut, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,float trkfit_mom_R, float cut_ext_mom)->bool {
						   bool passFirst = (trkquality > trkqual_cut)&&(trkfit_time < demfit_t0_max_cut)&&(t0err < t0err_cut)&&(nactive > nactive_cut)&&(d0 < d0_cut)&&(((tandip > tandip_min_cut) && (tandip < tandip_max_cut)))&&((lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut));
						   bool passMom = (cut_ext_mom < 0.5)&&(trkfit_mom_R > 85 && trkfit_mom_R < 200);
						   return passFirst&&passMom;
						   
						 },{"trkfit_time","demfit_t0_min_cut","demfit_t0_max_cut","trkquality","trkqual_cut","t0err","t0err_cut","nactive","nactive_cut","lh_d0","d0_cut","lh_tandip","tandip_min_cut","tandip_max_cut","lh_maxr","lh_maxr_min_cut","lh_maxr_max_cut","crvcoincs","tracksEvent_pass_trkpid","crvTimeCut","trkfit_mom_R","ext_mom_cut"})
						 );
  


  df_Nmin1_t0err=std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						    .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut, float t0err, float t0err_cut, int nactive, float nactive_cut, float d0,float d0_cut, float tandip, float tandip_min_cut, float tandip_max_cut, float lh_maxr,float lh_maxr_min_cut,float lh_maxr_max_cut, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,float trkfit_mom_R, float cut_ext_mom)->bool {
						      bool passFirst = (trkquality > trkqual_cut)&&((trkfit_time > demfit_t0_min_cut) &&(trkfit_time < demfit_t0_max_cut))&&(nactive > nactive_cut)&&(d0 < d0_cut)&&(((tandip > tandip_min_cut) && (tandip < tandip_max_cut)))&&((lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut));
						      bool passMom = (cut_ext_mom < 0.5)&&(trkfit_mom_R > 85 && trkfit_mom_R < 200);
						      return passFirst&&passMom;
						      
						    },{"trkfit_time","demfit_t0_min_cut","demfit_t0_max_cut","trkquality","trkqual_cut","t0err","t0err_cut","nactive","nactive_cut","lh_d0","d0_cut","lh_tandip","tandip_min_cut","tandip_max_cut","lh_maxr","lh_maxr_min_cut","lh_maxr_max_cut","crvcoincs","tracksEvent_pass_trkpid","crvTimeCut","trkfit_mom_R","ext_mom_cut"})
						    );
  
  
  
  
  df_Nmin1_nactive=std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						      .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut, float t0err, float t0err_cut, int nactive, float nactive_cut, float d0,float d0_cut, float tandip, float tandip_min_cut, float tandip_max_cut, float lh_maxr,float lh_maxr_min_cut,float lh_maxr_max_cut, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,float trkfit_mom_R, float cut_ext_mom)->bool {
                                                        bool passFirst = (trkquality > trkqual_cut)&&((trkfit_time > demfit_t0_min_cut) &&(trkfit_time < demfit_t0_max_cut))&&(t0err < t0err_cut)&&(d0 < d0_cut)&&(((tandip > tandip_min_cut) && (tandip < tandip_max_cut)))&&((lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut));
			                                bool passMom = (cut_ext_mom < 0.5)&&(trkfit_mom_R > 85 && trkfit_mom_R < 200);
                                                        return passFirst&&passMom;

                                                      },{"trkfit_time","demfit_t0_min_cut","demfit_t0_max_cut","trkquality","trkqual_cut","t0err","t0err_cut","nactive","nactive_cut","lh_d0","d0_cut","lh_tandip","tandip_min_cut","tandip_max_cut","lh_maxr","lh_maxr_min_cut","lh_maxr_max_cut","crvcoincs","tracksEvent_pass_trkpid","crvTimeCut","trkfit_mom_R","ext_mom_cut"})
                                                      );

   df_Nmin1_d0=std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						  .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut, float t0err, float t0err_cut, int nactive, float nactive_cut, float d0,float d0_cut, float tandip, float tandip_min_cut, float tandip_max_cut, float lh_maxr,float lh_maxr_min_cut,float lh_maxr_max_cut, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,float trkfit_mom_R, float cut_ext_mom)->bool {
                                                        bool passFirst = (trkquality > trkqual_cut)&&((trkfit_time > demfit_t0_min_cut) &&(trkfit_time < demfit_t0_max_cut))&&(t0err < t0err_cut)&&(nactive > nactive_cut)&&(((tandip > tandip_min_cut) && (tandip < tandip_max_cut)))&&((lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut));
			                                bool passMom = (cut_ext_mom < 0.5)&&(trkfit_mom_R > 85 && trkfit_mom_R < 200);
                                                        return passFirst&&passMom;

                                                      },{"trkfit_time","demfit_t0_min_cut","demfit_t0_max_cut","trkquality","trkqual_cut","t0err","t0err_cut","nactive","nactive_cut","lh_d0","d0_cut","lh_tandip","tandip_min_cut","tandip_max_cut","lh_maxr","lh_maxr_min_cut","lh_maxr_max_cut","crvcoincs","tracksEvent_pass_trkpid","crvTimeCut","trkfit_mom_R","ext_mom_cut"})
						  );
	
   
   df_Nmin1_tandip=std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						      .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut, float t0err, float t0err_cut, int nactive, float nactive_cut, float d0,float d0_cut, float tandip, float tandip_min_cut, float tandip_max_cut, float lh_maxr,float lh_maxr_min_cut,float lh_maxr_max_cut, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,float trkfit_mom_R, float cut_ext_mom)->bool {
                                                        bool passFirst = (trkquality > trkqual_cut)&&((trkfit_time > demfit_t0_min_cut) &&(trkfit_time < demfit_t0_max_cut))&&(t0err < t0err_cut)&&(nactive > nactive_cut)&&(d0 < d0_cut)&&((lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut));
			                                bool passMom = (cut_ext_mom < 0.5)&&(trkfit_mom_R > 85 && trkfit_mom_R < 200);
                                                        return passFirst&&passMom;

                                                      },{"trkfit_time","demfit_t0_min_cut","demfit_t0_max_cut","trkquality","trkqual_cut","t0err","t0err_cut","nactive","nactive_cut","lh_d0","d0_cut","lh_tandip","tandip_min_cut","tandip_max_cut","lh_maxr","lh_maxr_min_cut","lh_maxr_max_cut","crvcoincs","tracksEvent_pass_trkpid","crvTimeCut","trkfit_mom_R","ext_mom_cut"})
                                                      );


   df_Nmin1_maxr=std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						    .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut, float trkquality, float trkqual_cut, float t0err, float t0err_cut, int nactive, float nactive_cut, float d0,float d0_cut, float tandip, float tandip_min_cut, float tandip_max_cut, float lh_maxr,float lh_maxr_min_cut,float lh_maxr_max_cut, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, const std::vector<mu2e::TrackEvent>& tracksEvent, int crvCut,float trkfit_mom_R, float cut_ext_mom)->bool {
                                                        bool passFirst = (trkquality > trkqual_cut)&&((trkfit_time > demfit_t0_min_cut) &&(trkfit_time < demfit_t0_max_cut))&&(t0err < t0err_cut)&&(nactive > nactive_cut)&&(d0 < d0_cut)&&(((tandip > tandip_min_cut) && (tandip < tandip_max_cut)));
			                                bool passMom = (cut_ext_mom < 0.5)&&(trkfit_mom_R > 85 && trkfit_mom_R < 200);
                                                        return passFirst&&passMom;

                                                      },{"trkfit_time","demfit_t0_min_cut","demfit_t0_max_cut","trkquality","trkqual_cut","t0err","t0err_cut","nactive","nactive_cut","lh_d0","d0_cut","lh_tandip","tandip_min_cut","tandip_max_cut","lh_maxr","lh_maxr_min_cut","lh_maxr_max_cut","crvcoincs","tracksEvent_pass_trkpid","crvTimeCut","trkfit_mom_R","ext_mom_cut"})
                                                      );


						      ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////    ///////////
								
						    
   df_lh_maxr=std::make_shared<ROOT::RDF::RNode>((*df_var_defn)
						 .Filter([](float trkquality,float trkqual_cut)->bool {
						   return trkquality > trkqual_cut; },{"trkquality","trkqual_cut"},{"pass_trkqual"})
						 .Filter([](float trkfit_time, float demfit_t0_min_cut, float demfit_t0_max_cut)->bool {
						   return ((trkfit_time > demfit_t0_min_cut) &&(trkfit_time < demfit_t0_max_cut)); },{"trkfit_time","demfit_t0_min_cut","demfit_t0_max_cut"},{"pass_t0"})                              
						 .Filter([](float t0err, float t0err_cut)->bool { return t0err < t0err_cut; },{"t0err","t0err_cut"},{"pass_t0err"})
						 .Filter([](int nactive, float nactive_cut)->bool {
						   return nactive > nactive_cut; },{"nactive","nactive_cut"},{"pass_nactive"})
						 
						 .Filter([](float d0,float d0_cut)->bool { return d0 < d0_cut; },{"lh_d0","d0_cut"},{"pass_d0"})
						 .Filter([](float tandip, float tandip_min_cut, float tandip_max_cut)->bool { return ((tandip > tandip_min_cut) && (tandip < tandip_max_cut)); },{"lh_tandip","tandip_min_cut","tandip_max_cut"},{"pass_tandip"})
						 .Filter([](float lh_maxr,float lh_maxr_min_cut,float lh_maxr_max_cut, const std::vector<mu2e::TrackEvent>& tracksEvent)->bool {
						   return ((lh_maxr > lh_maxr_min_cut) && (lh_maxr < lh_maxr_max_cut)); },{"lh_maxr","lh_maxr_min_cut","lh_maxr_max_cut","tracksEvent_pass_trkpid"},{"pass_maxr"})
                                                );

   df_Nmin1_other=std::make_shared<ROOT::RDF::RNode>((*df_lh_maxr)
						     .Filter([](float trkfit_mom_R, float cut_ext_mom, const std::vector<mu2e::TrackEvent>& tracksEvent)->bool {
						      if (cut_ext_mom < 0.5)

							{
							  return trkfit_mom_R > 100 && trkfit_mom_R < 110;
							}
						      else
							return true;
						     },{"trkfit_mom_R","ext_mom_cut","tracksEvent_pass_trkpid"},{})
						    );
   
   df_pass_crv=std::make_shared<ROOT::RDF::RNode>((*df_lh_maxr)
						  //                                                 .Define("crvcoincs",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->const std::vector<mu2e::CrvHitInfoReco>& { return tracksEvent.at(0).get_CrvHitInfoReco(); },{"tracksEvent_pass_trkpid"})
                                                 .Filter([](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time, int crvCut)->bool {
                                                   bool passCRV = true;
						   //                                                   mu2e::TrackEvent trackEvent = tracksEvent.at(0);
                                                   float t_window_low = 100;//ns, to be optimized later to minimize deadtime and unvetoed rate
                                                   float t_window_high = 100; //ns,

						   bool considerEvent = false;
						   int size = 0;
						   
						   for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++) {
						     
						     mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(crvcoinc_index);
						     
						     if (crvcoinc.timeStart > 450 && crvcoinc.timeStart < 1550 && crvcoinc.timeEnd < 1690)
						       {
							 size++;
						       }
						   }
						   
						   if (size == crvcoincs.size())
						     {
						       considerEvent = true;
						     }
						   
                                                   for (int i = 0; i < crvcoincs.size(); i++)
                                                     {
                                                       mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(i);

						       if (crvCut == 0)
                                                         {
                                                           if (trkfit_time > crvcoinc.timeStart - t_window_low  && trkfit_time < crvcoinc.timeEnd + t_window_high)
                                                             passCRV = false;
                                                         }

						       else if (crvCut == 2)
                                                         {
                                                           //  std::cout << "here" << std::endl;                        \
                                                                                                                         
                                                           //if (TMath::Abs(trkfit_time - crvcoinc.time)<150)
							   if (trkfit_time - crvcoinc.time > -25 && trkfit_time - crvcoinc.time < 150)
                                                             passCRV = false;
                                                         }
                                                     }

						   return (passCRV==true && considerEvent==true);


                                                 },{"crvcoincs","trkfit_time","crvTimeCut"},{"pass_crv"})
                                                 );

   df_pass_momR=std::make_shared<ROOT::RDF::RNode>((*df_pass_crv)
                                                  .Filter([](float trkfit_mom_R, float cut_ext_mom)->bool {
                                                   if (cut_ext_mom < 0.5)
                                                     return trkfit_mom_R > 100 && trkfit_mom_R < 110;
						   else
                                                     return true;
                                                  },{"trkfit_mom_R","ext_mom_cut"},{"pass_ext_mom"})
                                                 );

   df_pass_signal_momR=std::make_shared<ROOT::RDF::RNode>((*df_pass_momR)
                                                        .Filter([](float trkfit_mom_R, float cut_sig_mom)->bool {
                                                          if (cut_sig_mom < 0.5)
                                                            return trkfit_mom_R > 103.6 && trkfit_mom_R < 104.9;
                                                          else
							    return true;
                                                        },{"trkfit_mom_R","sig_mom_cut"},{"pass_sig_mom"})
                                                        );


   std::cout << "EventWide R" << std::endl;
}

							    

  
  /*
						  
  df_pass_trkqual=std::make_shared<ROOT::RDF::RNode>((*df_goodRunSubrun)
                                                     .Define("tracksEvent_pass_trkqual",[](const std::vector<mu2e::TrackEvent>& tracksEvent_pass_goodRunSubrun,float trkqual_cut)->const std::vector<mu2e::TrackEvent>& {


                                                         return tracks_pass_trkqual(tracksEvent_pass_goodRunSubrun,trkqual_cut); },{"tracksEvent_pass_goodRunSubrun","trkqual_cut"})
                                                .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() > 0;},{"tracksEvent_pass_trkqual"},{"pass_trkqual"})
                                                );

   // t0 cut
   // checks if trackEvents pass t0 cut and if there are any trackEvents in event left after
  df_pass_t0=std::make_shared<ROOT::RDF::RNode>((*df_pass_trkqual)
                                                .Define("tracksEvent_pass_t0",[](const std::vector<mu2e::TrackEvent>& tracksEvent_pass_trkqual, float demfit_t0_min_cut, float demfit_t0_max_cut)->const std::vector<mu2e::TrackEvent>& { return tracks_pass_demfit_t0(tracksEvent_pass_trkqual,demfit_t0_min_cut,demfit_t0_max_cut); },{"tracksEvent_pass_trkqual","demfit_t0_min_cut","demfit_t0_max_cut"})
                                                .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() > 0; },{"tracksEvent_pass_t0"},{"pass_t0"})
                                                );

  df_nactive=std::make_shared<ROOT::RDF::RNode>((*df_pass_t0)
                                                .Define("tracksEvent_pass_nactive",[](const std::vector<mu2e::TrackEvent>& tracksEvent_pass_t0, float nactive_cut)->const std::vector<mu2e::TrackEvent>& { return tracks_pass_nactive(tracksEvent_pass_t0,nactive_cut); },{"tracksEvent_pass_t0","nactive_cut"})
                                                .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() > 0; },{"tracksEvent_pass_nactive"},{"pass_nactive"})
                                                );

  df_pass_upstream=std::make_shared<ROOT::RDF::RNode>((*df_nactive)
                                                .Define("tracksEvent_pass_upstream",[](const std::vector<mu2e::TrackEvent>& tracksEvent_pass_nactive)->const std::vector<mu2e::TrackEvent>& { return tracks_pass_upstream(tracksEvent_pass_nactive); },{"tracksEvent_pass_nactive"})
                                                 .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() > 0; },{"tracksEvent_pass_upstream"},{"pass_upstream"})
                                                      );

  // d0 cut
  // checks if trackEvents pass d0 cut and if there are any trackEvents in event left after
  df_pass_d0=std::make_shared<ROOT::RDF::RNode>((*df_pass_upstream)
                                                .Define("tracksEvent_pass_d0",[](const std::vector<mu2e::TrackEvent>& tracksEvent_pass_upstream,float d0_cut)->const std::vector<mu2e::TrackEvent>& { return tracks_pass_d0(tracksEvent_pass_upstream,d0_cut); },{"tracksEvent_pass_upstream","d0_cut"})
                                                .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() > 0; },{"tracksEvent_pass_d0"},{"pass_d0"})
                                                );

  
  // tandip cut
  // checks if trackEvents pass tandip cut and if there are any trackEvents in event left after
  df_pass_tandip=std::make_shared<ROOT::RDF::RNode>((*df_pass_d0)
                                                    .Define("tracksEvent_pass_tandip",[](const std::vector<mu2e::TrackEvent>& tracksEvent_pass_d0, float tandip_min_cut, float tandip_max_cut)->const std::vector<mu2e::TrackEvent>& { return tracks_pass_tandip(tracksEvent_pass_d0,tandip_min_cut,tandip_max_cut); },{"tracksEvent_pass_d0","tandip_min_cut","tandip_max_cut"})
                                                    .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() >0; },{"tracksEvent_pass_tandip"},{"pass_tandip"})
                                                );
  

   // maxr cut                                                                                                                                          
  // checks if trackEvents pass maxr cut and if there are any trackEvents in event left after                                                          
  df_lh_maxr=std::make_shared<ROOT::RDF::RNode>((*df_pass_tandip)
                                                .Define("tracksEvent_pass_lh_maxr",[](const std::vector<mu2e::TrackEvent>& tracksEvent_pass_d0,float lh_maxr_min_cut,float lh_maxr_max_cut)->const std::vector<mu2e::TrackEvent>& { return tracks_pass_lh_maxr(tracksEvent_pass_d0,lh_maxr_min_cut,lh_maxr_max_cut); },{"tracksEvent_pass_d0","lh_maxr_min_cut","lh_maxr_max_cut"})
                                                .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() > 0; },{"tracksEvent_pass_lh_maxr"},{"pass_lh_maxr"})
                                                );
  
 
  // trkpid
 // checks if trackEvents pass trkpid cut and if there are any trackEvents in event left after
 df=std::make_shared<ROOT::RDF::RNode>((*df_lh_maxr)
                                                    .Define("tracksEvent_pass_trkpid",[](const std::vector<mu2e::TrackEvent>& tracksEvent_pass_lh_maxr, int requested_trkpid, float trkpid_cut)->const std::vector<mu2e::TrackEvent>& {
							return tracks(tracksEvent_pass_lh_maxr,requested_trkpid,trkpid_cut);
						      },{"tracksEvent_pass_lh_maxr","requested_trkpid","trkpid_cut"})
						   .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() >0 && tracksEvent.size() < 2;},{"tracksEvent_pass_trkpid"},{"pass_trkpid"}) // require there be only one track in the event for now so that the trackTree created later is an event level tree. Otherwise, you'd have to directly analyze the tree outputted by this, containing tracksEvent.
						   );

 df_pass_crv=std::make_shared<ROOT::RDF::RNode>((*df)
						.Define("tracksEvent_pass_crv",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->const std::vector<mu2e::TrackEvent>& { return tracks_pass_crv(tracksEvent); },{"tracksEvent_pass_trkpid"})
						.Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() > 0; },{"tracksEvent_pass_crv"},{"pass_crv"})  );
 
    
 df_pass_momR=std::make_shared<ROOT::RDF::RNode>((*df_pass_crv)
						 .Define("tracksEvent_pass_momR",[](const std::vector<mu2e::TrackEvent>& tracksEvent_pass_crv)->const std::vector<mu2e::TrackEvent>& { return tracks_pass_momR(tracksEvent_pass_crv); },{"tracksEvent_pass_crv"})
						 .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() > 0; },{"tracksEvent_pass_momR"},{"pass_momR"})                                                                                                                                          
						 
						 );

 df_pass_signal_momR=std::make_shared<ROOT::RDF::RNode>((*df_pass_momR)
							.Define("tracksEvent_pass_signal_momR",[](const std::vector<mu2e::TrackEvent>& tracksEvent_pass_momR)->const std::vector<mu2e::TrackEvent>& { return tracks_pass_signal_momR(tracksEvent_pass_momR); },{"tracksEvent_pass_momR"})
							.Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() > 0; },{"tracksEvent_pass_signal_momR"},{"pass_signal_momR"})
							);
						 */
//}




  
						


