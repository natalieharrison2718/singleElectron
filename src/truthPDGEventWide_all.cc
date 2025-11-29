#include <iostream>
#include <fstream>
#include <chrono>
#include <algorithm>
#include <getopt.h>
#include <memory>
#include <string>
#include <vector>
#include <TFile.h>
#include <TH1D.h>
#include <TLorentzVector.h>
#include <ROOT/RDataFrame.hxx>
#include "EventWideTruthPDG_Plane.hh"
#include "TChain.h"
#include <map>
#include <cstdlib>
#include <ctime>
// Options
uint32_t nthreads=4; // on Natalie's laptop. More threads = more memory utilization. 

using namespace mu2e;

int main(int argc, char* argv[])
{

  std::time_t currentTime = std::time(nullptr);

  // Convert the time_t object to a tm structure representing local time
    // localtime returns a pointer to a static tm object, so no need to delete it.
  std::tm* localTime = std::localtime(&currentTime);

  // Convert the tm structure to a human-readable string using asctime
  // asctime also returns a pointer to a static buffer.
  char* timeString = std::asctime(localTime);
  
  // Print the local time
  std::cout << "The local start time is: " << timeString << std::endl;

  
  gErrorIgnoreLevel = kError;
  
  std::string input(argv[1]);
  std::string output_name(argv[2]);
  std::string track_Type = "electron";//(argv[3]); // what track are you looking for? e-, mu-, e+, mu+, etc
  //std::string stage(argv[4]);
  std::string selection(argv[3]);

  std::string crvTimeSelection = "dt150";
  //std::string crvTimeSelection = "dt_100_before_after";
  std::cout << "Input file is: " << input << std::endl;
  std::cout << "Selection is: " << selection << std::endl;
  
  // allows multipule threads; 
  ROOT::EnableImplicitMT(nthreads);  

  /*
  std::string output_preselect_tree_name = "truth_pdg_dt_100_windows_preselect_tree_" + selection + "_" + output_name;
  std::string output_select_tree_name = "truth_pdg_dt_100_windows_select_tree_" + selection + "_" +output_name;
  std::string output_start_hist_name = "truth_pdg_dt_100_windows_start_hist" + selection + "_" +output_name;
  std::string output_preselect_hist_name = "truth_pdg_dt_100_windows_preselect_hist_" + selection + "_" +output_name;
  std::string output_select_hist_name = "truth_pdg_dt_100_windows_select_hist_" + selection + "_" +output_name;
  std::string output_Nmin1_hist_name = "truth_pdg_dt_100_windows_Nmin1_hist_" + selection + "_" +output_name;
  std::string output_Nmin1_other_hist_name = "truth_pdg_dt_100_windows_Nmin1_no_CRV_hist_" + selection + "_" +output_name;
  */
  
  std::string output_preselect_tree_name = "truth_pdg_dt_150_preselect_tree_" + selection + "_" + output_name;
  std::string output_select_tree_name = "truth_pdg_dt_150_select_tree_" + selection + "_" +output_name;
  std::string output_start_hist_name = "truth_pdg_dt_150_start_hist" + selection + "_" +output_name;
  std::string output_preselect_hist_name = "truth_pdg_dt_150_preselect_hist_" + selection + "_" +output_name;
  std::string output_select_hist_name = "truth_pdg_dt_150_select_hist_" + selection + "_" +output_name;
  std::string output_Nmin1_hist_name = "truth_pdg_dt_150_Nmin1_hist_" + selection + "_" +output_name;
  std::string output_Nmin1_other_hist_name = "truth_pdg_dt_150_Nmin1_no_CRV_hist_" + selection + "_" +output_name;
  
  std::map<std::string, std::shared_ptr<ROOT::RDF::RNode> EventWideTruthPDG_Plane::*> dataFrameMap;

  // see what is needed by trkpid and crv Rates
  std::vector<std::string> branchList = {"trkfit_mom_R","trkfit_time","t0err","nactive","nhits","lh_maxr","lh_d0","lh_tandip","trkquality","fitcon","calo_E","calo_dt","calo_E_over_tracker_p","crvcoincs_reco","crvcoincs_mc","pdg_parent","pdg_child","event_num","event_subrun","sector_number","plane_primary_x","plane_primary_y","plane_primary_z","plane_pos_x","plane_pos_y","plane_pos_z"};

  // preselection
  dataFrameMap["preselect"]=&EventWideTruthPDG_Plane::df_var_defn;
  // all cuts through crv
  dataFrameMap["all"]=&EventWideTruthPDG_Plane::df_lh_maxr;
  // N-1 plots trkqual
  dataFrameMap["Nmin1_trkqual"]=&EventWideTruthPDG_Plane::df_Nmin1_trkqual;
  dataFrameMap["Nmin1_t0"]=&EventWideTruthPDG_Plane::df_Nmin1_t0;
  dataFrameMap["Nmin1_t0err"]=&EventWideTruthPDG_Plane::df_Nmin1_t0err;
  dataFrameMap["Nmin1_nactive"]=&EventWideTruthPDG_Plane::df_Nmin1_nactive;
  dataFrameMap["Nmin1_d0"]=&EventWideTruthPDG_Plane::df_Nmin1_d0;
  dataFrameMap["Nmin1_tandip"]=&EventWideTruthPDG_Plane::df_Nmin1_tandip;
  dataFrameMap["Nmin1_maxr"]=&EventWideTruthPDG_Plane::df_Nmin1_maxr;
  dataFrameMap["Nmin1_other"]=&EventWideTruthPDG_Plane::df_Nmin1_other;


 std::vector<ROOT::RDF::TH1DModel> hists;
 
 hists.push_back({"trkquality","trkquality",200,0,1}); // output of a NN 
 hists.push_back({"trkfit_mom_R","trkfit_momR",3000,0,300}); // track fit momentum
 hists.push_back({"trkfit_momerr","trkfit_momerr",3000,0,30}); // error on track fit momentum
 hists.push_back({"t0err","t0_err",200,0,5}); // error on t0 at center of tracker
 hists.push_back({"lh_maxr","lh_maxR",200,0,1000}); // loop helix maxr
 hists.push_back({"lh_d0","lh_d0",200,0,600}); // loop helix d0
 hists.push_back({"lh_tandip","lh_tandip",200,0,4}); // loop helix tandip
 hists.push_back({"nactive","nactive",100,0,100}); // number of active hits in the tracker
 hists.push_back({"trkfit_time","trkfit_time",200,0,1700}); // t0 of the track fit at the entrance of the tracker
 hists.push_back({"nhits","nhits",150,0,150}); // number of hits in the tracker
 hists.push_back({"nnullambig","nnullambig",150,0,150}); // number of hits with L/R ambiguity
 hists.push_back({"nmatactive","nmatactive",150,0,150}); // number of materially active hits?
 hists.push_back({"frac_active_hits","frac_active_hits",100,0,1}); // fraction of hits that are active
 hists.push_back({"frac_hits_LHR_ambig","frac_hits_LHR_ambig",100,0,1}); // fraction of hits with L/R ambiguity
 hists.push_back({"frac_hits_nmatactive","frac_hits_nmatactive",100,0,1}); // fraction of hits that are materially active?
 hists.push_back({"fitcon","fitcon",200,-1.1,1.1}); // track convergence
 hists.push_back({"mc_p_difference","mc_p_difference",1000,0,10}); // difference between momentum of MC track at entrance and exit of tracker 
  hists.push_back({"momres","momres",200,-3,3}); // reco mom at entrance - MC mom at entrance 
  hists.push_back({"absmomres","absmomres",200,0,3});

  hists.push_back({"calo_E","calo_E",200,0,300}); // calorimeter hit energy deposition
  hists.push_back({"calo_dt","calo_dt",200,-10,10}); // calorimeter hit dt for e- hyp (?)
  hists.push_back({"calo_E_over_tracker_p","calo_E_over_tracker_p",200,0,1}); // calorimeter hit edep / trkfit momentum. To be used with dt in a LHR algorithm for TrkPID. Also used with dt as 2 of 5 variables as inputs to a NN for TrkPID developed by Caltech group. 
 
  std::vector<std::string> cachelist={"w"};

  std::transform(hists.begin(),hists.end(),std::back_inserter(cachelist),[](const ROOT::RDF::TH1DModel& histDef) { return histDef.fName.Data(); });

  ROOT::RDF::RResultPtr<TH1D> h;

  TChain chain("EventNtuple/ntuple");

  std::ifstream infile(input.c_str());
  std::string filename;

  while (std::getline(infile, filename)) {
    // Optionally trim whitespace here
    //std::cout << "filename = " << filename << std::endl;
    if (!filename.empty()) {
        chain.Add(filename.c_str());
    }
  }

  
  ROOT::RDataFrame d(chain);
  //  auto dRange = d.Range(10000); // only if you want to run a subset of events. Must turn off multithreading to use this. 

  std::shared_ptr<ROOT::RDF::RNode> df = std::make_shared<ROOT::RDF::RNode>(d); 
  
  std::string outDir="../output_dir";//argv[optind++];   

  std::string outFilePreselectTreePrefix=outDir+"/" + track_Type + "_" + selection + "_" + output_preselect_tree_name.c_str();
  std::string outFileSelectTreePrefix=outDir+"/" + track_Type + "_" + output_select_tree_name.c_str();
  std::string outFileStartHistPrefix=outDir+"/" + track_Type + "_" + selection + "_" + output_start_hist_name.c_str();
  std::string outFilePreselectHistPrefix=outDir+"/" + track_Type + "_" + selection + "_" + output_preselect_hist_name.c_str();
  std::string outFileSelectHistPrefix=outDir+"/" + track_Type + "_" + output_select_hist_name.c_str();
  std::string outFileNmin1HistPrefix=outDir+"/" + track_Type + "_" + output_Nmin1_hist_name.c_str();
  std::string outFileNmin1OtherHistPrefix=outDir+"/" + track_Type + "_" + output_Nmin1_other_hist_name.c_str();
  
  std::string outTree="outTree";
  
  uint32_t nevents = df->Count().GetValue();
  
  std::string cut = "";
  // created as a heap variable... should be deleted automatically
  EventWideTruthPDG_Plane a(df, track_Type, selection,crvTimeSelection);

  
  std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
  // preselection tree
  //  (a.*(dataFrameMap["preselect"]))->Snapshot(outTree,outFilePreselectTreePrefix,branchList);


  // HERE
  // select tree
  (a.*(dataFrameMap["all"]))->Snapshot(outTree,outFileSelectTreePrefix,branchList);

  std::time_t after_currentTime = std::time(nullptr);
  std::tm* after_localTime = std::localtime(&after_currentTime);
  char* after_timeString = std::asctime(after_localTime);

  std::cout << "The local end time after select tree is: " << after_timeString << std::endl;
  
  //(a.*(dataFrameMap["all"]))->Report();
  
  std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
  std::cout << "\t\t" << std::chrono::duration_cast<std::chrono::milliseconds>(end - begin).count() << " ms, " << nevents / std::chrono::duration_cast<std::chrono::milliseconds>(end - begin).count() << " kHz" << std::endl;
  std::cout << "processed " << nevents << " events" << std::endl;

  
  std::cout << "preselection hists" << std::endl;

  bool ifHist = false;

  if (ifHist == true)
    {
      
      // after preselection hists
      TFile *fout_hist_preselect = new TFile(outFilePreselectHistPrefix.c_str(), "RECREATE");

      // use cache once for all hists is better than a.*(dataFrameMap["preselect"]->Histo1D(...)) 20 times.
      ROOT::RDF::RNode cache_preselect=(a.*(dataFrameMap["preselect"]))->Cache(cachelist);
      for(const ROOT::RDF::TH1DModel& hdef : hists)
	{
	  h=cache_preselect.Histo1D(hdef,hdef.fName.Data(),"w");// "w"
	  h->Write(hdef.fName);
	}
      
      fout_hist_preselect->Close();
      delete fout_hist_preselect;

      std::cout << "selection hists" << std::endl;
      // after selection hists
      TFile *fout_hist_select = new TFile(outFileSelectHistPrefix.c_str(), "RECREATE");

      ROOT::RDF::RNode cache_select=(a.*(dataFrameMap["all"]))->Cache(cachelist);
      for(const ROOT::RDF::TH1DModel& hdef : hists)
	{
	  h=cache_select.Histo1D(hdef,hdef.fName.Data(),"w");// "w"
	  h->Write(hdef.fName);
	}
      
      fout_hist_select->Close();
      delete fout_hist_select;
      
    }    
      // tried to use these statments: h = (a.*(dataFrameMap["Nmin1_trkqual"]))->Histo1D(hdef, hdef.fName.Data(), "w");
      // but kept resulting in null result pointers... 
      
      /*
  std::cout << "N-1 hists" << std::endl;
  // N-1 plots
  TFile *fout_hist_Nmin1 = new TFile(outFileNmin1HistPrefix.c_str(),"RECREATE");
  
  ROOT::RDF::TH1DModel *Nmin1_trkquality = new ROOT::RDF::TH1DModel("trkquality","trkquality",200,0,1);
  //  ROOT::RDF::TH1DModel *Nmin1_trkfit_momR = new ROOT::RDF::TH1DModel("Nmin1_trkfit_momR","Nmin1_momR_fine",3000,0,300);
  //ROOT::RDF::TH1DModel *Nmin1_trkfit_momerr = new ROOT::RDF::TH1DModel("Nmin1_trkfit_momerr","Nmin1_trkfit_momerr",100,0,30);
  ROOT::RDF::TH1DModel *Nmin1_t0err = new ROOT::RDF::TH1DModel("t0err","t0err",200,0,5);
  ROOT::RDF::TH1DModel *Nmin1_maxr = new ROOT::RDF::TH1DModel("lh_maxr","lh_maxr",200,0,1000);
  ROOT::RDF::TH1DModel *Nmin1_d0 = new ROOT::RDF::TH1DModel("lh_d0","lh_d0",200,0,600);
  ROOT::RDF::TH1DModel *Nmin1_tandip = new ROOT::RDF::TH1DModel("lh_tandip","lh_tandip",200,0,4);
  ROOT::RDF::TH1DModel *Nmin1_nactive = new ROOT::RDF::TH1DModel("nactive","nactive",100,0,100);
  ROOT::RDF::TH1DModel *Nmin1_t0 = new ROOT::RDF::TH1DModel("trkfit_time","trkfit_time",200,0,1700);

  ROOT::RDF::RNode cache_trkqual=(a.*(dataFrameMap["Nmin1_trkqual"]))->Cache(cachelist);
  std::cout << "cache trkqual" << std::endl;
  ROOT::RDF::RNode cache_t0=(a.*(dataFrameMap["Nmin1_t0"]))->Cache(cachelist);
  std::cout << "cache t0" << std::endl;
  ROOT::RDF::RNode cache_t0err=(a.*(dataFrameMap["Nmin1_t0err"]))->Cache(cachelist);
  std::cout << "cache t0err" << std::endl;
  ROOT::RDF::RNode cache_nactive=(a.*(dataFrameMap["Nmin1_nactive"]))->Cache(cachelist);
  std::cout << "cache nactive" << std::endl;
  ROOT::RDF::RNode cache_d0=(a.*(dataFrameMap["Nmin1_d0"]))->Cache(cachelist);
  std::cout << "cache d0" << std::endl;
  ROOT::RDF::RNode cache_tandip=(a.*(dataFrameMap["Nmin1_tandip"]))->Cache(cachelist);
  std::cout << "cache tandip" << std::endl;
  ROOT::RDF::RNode cache_maxr=(a.*(dataFrameMap["Nmin1_maxr"]))->Cache(cachelist);
  std::cout << "cache maxr" << std::endl;

  ROOT::RDF::RResultPtr<TH1D> h_Nmin1_trkquality = cache_trkqual.Histo1D(*Nmin1_trkquality,(*Nmin1_trkquality).fName.Data(),"w");
  ROOT::RDF::RResultPtr<TH1D> h_Nmin1_t0 = cache_t0.Histo1D(*Nmin1_t0,(*Nmin1_t0).fName.Data(),"w");
  ROOT::RDF::RResultPtr<TH1D> h_Nmin1_t0err = cache_t0err.Histo1D(*Nmin1_t0err,(*Nmin1_t0err).fName.Data(),"w");
  ROOT::RDF::RResultPtr<TH1D> h_Nmin1_nactive = cache_nactive.Histo1D(*Nmin1_nactive,(*Nmin1_nactive).fName.Data(),"w");
  ROOT::RDF::RResultPtr<TH1D> h_Nmin1_d0 = cache_d0.Histo1D(*Nmin1_d0,(*Nmin1_d0).fName.Data(),"w");
  ROOT::RDF::RResultPtr<TH1D> h_Nmin1_tandip = cache_tandip.Histo1D(*Nmin1_tandip,(*Nmin1_tandip).fName.Data(),"w");
  ROOT::RDF::RResultPtr<TH1D> h_Nmin1_maxr = cache_maxr.Histo1D(*Nmin1_maxr,(*Nmin1_maxr).fName.Data(),"w");


  h_Nmin1_trkquality->Write((*Nmin1_trkquality).fName);
  h_Nmin1_t0->Write((*Nmin1_t0).fName);
  h_Nmin1_t0err->Write((*Nmin1_t0err).fName);
  h_Nmin1_nactive->Write((*Nmin1_nactive).fName);
  h_Nmin1_d0->Write((*Nmin1_d0).fName);
  h_Nmin1_tandip->Write((*Nmin1_tandip).fName);
  h_Nmin1_maxr->Write((*Nmin1_maxr).fName);

  // no need to reset nodes.
  
  fout_hist_Nmin1->Close();
  */

  // N-1 other, no CRV
  /*
  std::cout << "N-1 other no CRV plots" << std::endl;
  TFile *fout_hist_Nmin1_other = new TFile(outFileNmin1OtherHistPrefix.c_str(),"RECREATE");

  ROOT::RDF::RNode Nmin1_other_cache=(a.*(dataFrameMap["Nmin1_other"]))->Cache(cachelist);
  for(const ROOT::RDF::TH1DModel& hdef : hists)
    {
      std::cout << "hist = " << hdef.fName.Data() << std::endl;
      h=Nmin1_other_cache.Histo1D(hdef,hdef.fName.Data(),"w");// "w"  
                                                                  
      h->Write(hdef.fName);
    }

  fout_hist_Nmin1_other->Close();

  //  auto report = (a.*(dataFrameMap["all"]))->Report();
  */
  /*
  std::string outname = "rdf_report_truth_PDG_" + output_name;



  freopen(outname.c_str(), "w", stdout);
  report->Print();
  fclose(stdout);

  */

  std::time_t after2_currentTime = std::time(nullptr);
  std::tm* after2_localTime = std::localtime(&after2_currentTime);
  char* after2_timeString = std::asctime(after2_localTime);

  std::cout << "The local end time after histograms is: " << after2_timeString << std::endl;


  return 0;

}


    
    



 
