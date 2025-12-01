/*
  EventWide class has an RDataFrame node and transformations get performed on this node. In the program that is ... a instance of this class, the node will call actions later on and columns defined here will be saved as columns in an output TTree or histograms. 
 */

#include <vector>
#include "EventWide.hh"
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

EventWide::EventWide(std::shared_ptr<ROOT::RDF::RNode> rootdf, std::string track_Type, std::string selection, std::string crvTimeSelection)  {


   int crvTimeCut = -1;
  if (crvTimeSelection=="dt150")
    crvTimeCut = 2;
  else
    crvTimeCut = 0;


  crvTimeCut=2;
  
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

  // track_pid is the "requested" trk_pid you want to look at in your analysis. Right now this is configured to look at one only, i.e. electrons or muons, but this could be changed.                                                              
  int track_pid = -1;

  if(track_Type=="muon")
    track_pid = 13;
  else if (track_Type=="electron")
    track_pid = 11;
  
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
					     .Define("requested_trkpid", [track_pid] { return track_pid; })
					     );
  
  // demfit, demlh, and demmcsim are already branches in the ntuple
  // create a branch for each event that stores a vector of the trkqual of the various tracks in the event and another for the pdg of the tracks (the pdg of the track fit hypothesis) in the event. TrackEvents are generated, collecting all the event level information into one TrackEvent object. Some cuts are applied within creation of the TrackEvents to remove tracks that aren't downstream electron fits and aren't downstream tracks. After that is complete, a filter is applied that the event contains at least one track surviving the cuts.
  df_event=std::make_shared<ROOT::RDF::RNode>((*df_cuts)
					      .Define("w",[]()->float{
                                                return 1.0;},{}) // defined in case we need weights later
					      .Define("event_number",[]() { static int current_event = 0; return current_event++; })
					      .Define("tracksEvent",[](const std::vector<std::vector<mu2e::SimInfo>>&  trkmcsim, const std::vector<std::vector<mu2e::SurfaceStepInfo>>& trksegsmc,const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo, const std::vector<std::vector<mu2e::LoopHelixInfo>>& loopHelixInfo, const ROOT::VecOps::RVec<Int_t>& nhits, const ROOT::VecOps::RVec<Int_t>& nactive, const ROOT::VecOps::RVec<Float_t>& trkqual, const ROOT::VecOps::RVec<Int_t>& trk_status, int event_num, int event_run, int event_subrun, const ROOT::VecOps::RVec<Int_t>& track_pdg, int sectorNumber, const ROOT::VecOps::RVec<Float_t>& track_fitcon, const ROOT::VecOps::RVec<Int_t>& track_nmatactive, const ROOT::VecOps::RVec<Int_t>& track_nnullambig,const ROOT::VecOps::RVec<Float_t>& calo_edep, const ROOT::VecOps::RVec<Float_t>& calo_dt,const ROOT::VecOps::RVec<Float_t>& plane_primary_x, const ROOT::VecOps::RVec<Float_t>& plane_primary_y, const ROOT::VecOps::RVec<Float_t>& plane_primary_z, const ROOT::VecOps::RVec<Float_t>& plane_pos_x, const ROOT::VecOps::RVec<Float_t>& plane_pos_y, const ROOT::VecOps::RVec<Float_t>&  plane_pos_z)->std::vector<mu2e::TrackEvent> {

						  std::vector<mu2e::TrackEvent> trackEvents = makeTrackEvent(trkmcsim,trksegsmc,trkSegsInfo, loopHelixInfo, nhits, nactive, trkqual, trk_status, event_num, event_run, event_subrun, track_pdg, sectorNumber, track_fitcon, track_nmatactive, track_nnullambig, calo_edep, calo_dt);
						  
						  return trackEvents;
						      
						  
						  //return makeEventTruthPDG_Plane(trkmcsim, trksegsmc,trksegs, trksegpars_lh, nhits, nactive, trkqual, trk_status, event_num, event_run, event_subrun, crvcoincs, crvcoincsmc, track_pdg, sectorNumber, track_fitcon, track_nmatactive, track_nnullambig, calo_edep, calo_dt, plane_primary_x, plane_primary_y, plane_primary_z, plane_pos_x, plane_pos_y, plane_pos_z);

						}, {"trkmcsim","trksegsmc","trksegs","trksegpars_lh","trk.nhits","trk.nactive","trkqual.result","trk.status","event","run","subrun","trk.pdg","crvsummarymc.sectorNumber","trk.fitcon","trk.nmatactive","trk.nnullambig","trkcalohit.edep","trkcalohit.dt","crvcoincsmcplane.primary.fCoordinates.fX","crvcoincsmcplane.primary.fCoordinates.fY","crvcoincsmcplane.primary.fCoordinates.fZ","crvcoincsmcplane.pos.fCoordinates.fX","crvcoincsmcplane.pos.fCoordinates.fY","crvcoincsmcplane.pos.fCoordinates.fZ"})
					      
					      .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool { return tracksEvent.size() > 0; },{"tracksEvent"},{"passEntrance_And_EMinusFit"}) // break up makeEventTruthPDG if desired to have upstream and EminusFit and pass through tracker entrance checks be separate methods in Definces.cc called in separate nodes in this file
					      );
  
  // A printout statement is made to indicate how many events have been processed. Sometimes this stops after a certain amount
  df_event->Foreach([](int event_number){
    if (event_number % 100000 == 0)
      std::cout << "Processing event: " << event_number << std::endl; },{"event_number"});
  

  // The trackEvents previously defined are passed to a method that checks if the number of nactive hits in the trackEvents exceeds the cut value. It tosses any trackEvents that don't satisfy the requirement. After, a filter is applied to the vector of trackEvents, checking it contains at least one trackEvent

  // trkqual

  df_pass_upstream=std::make_shared<ROOT::RDF::RNode>((*df_event)
                                                      .Define("tracksEvent_pass_upstream",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->std::vector<mu2e::TrackEvent> {
							  return tracks_pass_upstream(tracksEvent); },{"tracksEvent"})
                                                      .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool {
                                                        return tracksEvent.size() > 0; },{"tracksEvent_pass_upstream"},{"pass_upstream"})
                                                      );

  
  df_pass_trkpid=std::make_shared<ROOT::RDF::RNode>((*df_pass_upstream)
                                                    .Define("tracksEvent_pass_trkpid",[](const std::vector<mu2e::TrackEvent>& tracksEvent, int requested_trkpid, float trkpid_cut)->std::vector<mu2e::TrackEvent> {
                                                        return tracks_pass_trkpid(tracksEvent,requested_trkpid,trkpid_cut);
                                                      },{"tracksEvent_pass_upstream","requested_trkpid","trkpid_cut"})
						    .Filter([](const std::vector<mu2e::TrackEvent>& tracksEvent)->bool {
						      
						      return tracksEvent.size() == 1;},{"tracksEvent_pass_trkpid"},{"pass_trkpid"}) // require there be only one track in the event for now so that the trackTree created later is an event level \
 tree. Otherwise, you'd have to directly analyze the tree outputted by this, containing tracksEvent_pass_trkpid.         
                                                    );

  
  df_var_defn=std::make_shared<ROOT::RDF::RNode>((*df_pass_trkpid)
						 .Define("trackEvent0",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->mu2e::TrackEvent { return tracksEvent.at(0); }, {"tracksEvent_pass_trkpid"})
						 .Define("trkfit_mom_R",[](mu2e::TrackEvent trackEvent0)->float {
						   return trackEvent0.get_trkfit_mom().R(); },{"trackEvent0"})
                                                 .Define("trkfit_momerr",[](mu2e::TrackEvent trackEvent0)->float {
						   return trackEvent0.get_trkfit_momerr(); },{"trackEvent0"})
                                                 .Define("trkfit_time",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_trkfit_time(); },{"trackEvent0"})
						 .Define("t0err",[](mu2e::TrackEvent trackEvent0)->float {
						   return trackEvent0.get_loophelix_t0err(); },{"trackEvent0"})
                                                 .Define("nactive",[](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_nactive0(); },{"trackEvent0"})
						 .Define("nhits",[](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_nhits0(); },{"trackEvent0"})                     
						 .Define("nnullambig",[](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trk_nnullambig0(); },{"trackEvent0"})                                                
                                                 .Define("nmatactive",[](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_trk_nmatactive0(); },{"trackEvent0"})                                                 
                                                 .Define("lh_maxr",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_loophelix_maxr(); },{"trackEvent0"})
						 .Define("lh_d0",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_loophelix_d0(); },{"trackEvent0"})
                                                 .Define("lh_tandip",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_loophelix_tanDip(); },{"trackEvent0"})
                                                 .Define("trkquality",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_trkqual(); },{"trackEvent0"})
						 .Define("fitcon",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_trk_fitcon(); },{"trackEvent0"})                                                         
						 .Define("trk_status",[] (mu2e::TrackEvent trackEvent0)->int  { return trackEvent0.get_trk_status(); },{"trackEvent0"})
                                                 .Define("mc_p_entrance",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_mc_mom_entrance(); },{"trackEvent0"})
                                                 .Define("mc_p_exit",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_mc_mom_exit(); },{"trackEvent0"})
                                                 .Define("trk_p_entrance",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_trk_mom_entrance(); },{"trackEvent0"})
						 .Define("trk_p_center",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_trk_mom_center(); },{"trackEvent0"})
						 .Define("trk_p_exit",[](mu2e::TrackEvent trackEvent0)->float { return trackEvent0.get_trk_mom_exit(); },{"trackEvent0"})
						 .Define("mc_p_difference",[](float mc_p_entrance, float mc_p_exit)->float { return (mc_p_entrance - mc_p_exit); },{"mc_p_entrance","mc_p_exit"})                                                
						 .Define("momres",[](float mc_p_entrance, float trk_p_entrance)->float { return mc_p_entrance - trk_p_entrance; },{"mc_p_entrance","trk_p_entrance"})
						 .Define("calo_E",[] (mu2e::TrackEvent trackEvent0)->float  { return trackEvent0.get_calo_E(); },{"trackEvent0"})
						 .Define("calo_dt",[] (mu2e::TrackEvent trackEvent0)->float  { return trackEvent0.get_calo_dt(); },{"trackEvent0"})
						 .Define("pdg_parent",[](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_sim_pdg_parent(); },{"trackEvent0"})
						 .Define("pdg_parent_mom",[](mu2e::TrackEvent trackEvent0)->int {return trackEvent0.get_sim_pdg_parent_mom(); },{"trackEvent0"})
						 .Define("pdg_child",[](mu2e::TrackEvent trackEvent0)->int {	return trackEvent0.get_sim_pdg_child(); },{"trackEvent0"})
						 .Define("event_num",[](mu2e::TrackEvent trackEvent0)->int {	return trackEvent0.get_event_num(); },{"trackEvent0"})
						 .Define("event_subrun",[](mu2e::TrackEvent trackEvent0)->int {   return trackEvent0.get_event_subrun(); },{"trackEvent0"})
						 .Define("calo_E_over_tracker_p",[] (float calo_E, float trkfit_mom_R)->float  {
						   if (calo_E/trkfit_mom_R < 0.00001)
						     return -1;
						   else
						     return calo_E/trkfit_mom_R; },{"calo_E","trkfit_mom_R"})
   
						 //						 .Define("crvcoincs",[](const std::vector<mu2e::TrackEvent>& tracksEvent)->std::vector<mu2e::CrvHitInfoReco> { return tracksEvent.at(0).get_CrvHitInfoReco(); },{"tracksEvent_pass_trkpid"})
						 .Define("frac_active_hits",[](int nactive, int nhits)->float { return ((float) nactive) / ((float) nhits); },{"nactive","nhits"})
						 .Define("frac_hits_LHR_ambig",[](int nnullambig, int nhits)->float { return ((float) nnullambig) / ((float) nhits); },{"nnullambig","nhits"})
						 .Define("frac_hits_nmatactive",[](int nmatactive, int nhits)->float { return ((float) nmatactive) / ((float) nhits); },{"nmatactive","nhits"})
						 .Define("crvcoincs_reco",[](const std::vector<mu2e::CrvHitInfoReco>& crvcoincs)->std::vector<mu2e::CrvHitInfoReco> { return crvcoincs; },{"crvcoincs"})
						 .Define("crvcoincs_mc",[](const std::vector<mu2e::CrvHitInfoMC>& crvcoincsmc)->std::vector<mu2e::CrvHitInfoMC> { return crvcoincsmc; },{"crvcoincsmc"})
						 .Define("sector_number",[](int sector_number)->int { return sector_number; },{"crvsummarymc.sectorNumber"})
						 .Define("cosmic_mom",[](mu2e::TrackEvent trackEvent0)->int { return trackEvent0.get_sim_pdg_parent_mom(); },{"trackEvent0"})
						 );

  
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



}

							    

  
						


