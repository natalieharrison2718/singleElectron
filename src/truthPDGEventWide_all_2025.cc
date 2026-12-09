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
#include "EventWide2025.hh"
#include "TChain.h"
#include "TChainElement.h"
#include "TSystem.h"
#include <map>
#include <cstdlib>
#include <ctime>
// Options
//uint32_t nthreads=4; // on Natalie's laptop. More threads = more memory utilization. 

using namespace mu2e;

int main(int argc, char* argv[])
{

  // Basic argument check to avoid argv out-of-range crashes
  if (argc < 5) {
    std::cerr << "Usage: " << argv[0] << " <input_list> <output_name> <selection> <cuts>\n";
    return 1;
  }

  if (gSystem->Load("libeventntuple_dict") < 0 ||
      gSystem->Load("libsingleelectron_dict") < 0) {
    std::cerr << "Error: could not load EventNtuple or singleElectron ROOT dictionaries.\n";
    return 1;
  }

  std::time_t currentTime = std::time(nullptr);

  // Convert the time_t object to a tm structure representing local time
  std::tm* localTime = std::localtime(&currentTime);
  char* timeString = std::asctime(localTime);
  std::cout << "The local start time is: " << timeString << std::endl;
  
  gErrorIgnoreLevel = kError;
  
  std::string input(argv[1]);
  std::string output_name(argv[2]);
  std::string track_Type = "electron";
  std::string selection(argv[3]);
  std::string cuts(argv[4]);


  
  std::string crvTimeSelection = "dt150";
  std::cout << "Input file is: " << input << std::endl;
  std::cout << "Selection is: " << selection << std::endl;
  
  // allows multipule threads;
  unsigned int nthreads = std::thread::hardware_concurrency();
  if (nthreads == 0) nthreads = 1;
  // Optional override:
  //   export SE_NTHREADS=8
  if (const char* env_p = std::getenv("SE_NTHREADS")) {
    int parsed = std::atoi(env_p);
    if (parsed > 0) nthreads = static_cast<unsigned int>(parsed);
  }
  std::cout << "Using ROOT implicit MT threads: " << nthreads << std::endl;
  ROOT::EnableImplicitMT(nthreads);  // if you us Range, you must disable this
  
  std::map<std::string, std::shared_ptr<ROOT::RDF::RNode> EventWide2025::*> dataFrameMap;
  dataFrameMap["all"] = nullptr;
  dataFrameMap["all2"] = nullptr;
  
  std::vector<std::string> branchList = {"trkfit_mom_R","trkfit_time","t0err","nactive","nhits","lh_maxr","lh_d0","lh_tandip","trkquality","fitcon","calo_E","calo_dt","calo_E_over_tracker_p","crvcoincs_reco","crvcoincs_mc","pdg_parent","pdg_child","event_num","event_subrun","sector_number","pdg_parent_mom","plane_pos_x","plane_pos_y","plane_pos_z","plane_primary_x","plane_primary_y","plane_primary_z","plane_primary_pdgId","plane_primary_primaryE","plane_primary_KE","trigger_crvcoinc","min_dT","absolute_min_dT","vetoed_coincs_standard","vetoed_coincs_sector","trkpid_score"};
  branchList.push_back("trkpid_available");


  std::string noCut = "none";
  std::string allCut = "all";
  std::string timeCut = "time";

  size_t found_none = cuts.find(noCut);
  size_t found_all = cuts.find(allCut);
  size_t found_time = cuts.find(timeCut);
  if(found_none!=std::string::npos){
    dataFrameMap["all"]=&EventWide2025::df_var_defn;
  }
  else if (found_time!=std::string::npos){
    dataFrameMap["all"]=&EventWide2025::df_pass_trk_cuts_coinc_time_cuts;
  }
  else
    {
      dataFrameMap["all"]=&EventWide2025::df_pass_trk_cuts_coinc_cuts;
    }
  
  //df_pass_trk_cuts;
  //  std::shared_ptr<ROOT::RDF::RNode> df_pass_trk_cuts_coinc_cuts;  
  
  //  dataFrameMap["all"]=&EventWide2025::df_lh_maxr;
  dataFrameMap["all2"]=&EventWide2025::df_pass_all_cuts;
 

  TChain chain("EventNtuple/ntuple");


  std::vector<std::string> filenames; // Vector to store filenames
  std::ifstream infile(input.c_str());
  std::string filename;
  
  while (std::getline(infile, filename)) {
    if (!filename.empty()) {
      filenames.push_back(filename);
    }
  }



  filenames.shrink_to_fit();
  
  for (const auto& f : filenames) {
    chain.Add(f.c_str());
  }
  
  
  if (chain.GetNtrees() == 0) {
    std::cerr << "Error: TChain has no files. Check input list contents." << std::endl;
    return 3;
  }

  if (chain.LoadTree(0) < 0) {
    std::cerr << "Error: could not load the first input tree.\n";
    return 3;
  }

  const bool hasTrackPid = chain.GetBranch("trkpid.result") != nullptr;
  // A single graph cannot safely switch PID modes between files in a TChain.
  const auto* chainFiles = chain.GetListOfFiles();
  for (int i = 0; i < chainFiles->GetEntries(); ++i) {
    const auto* element = static_cast<const TChainElement*>(chainFiles->At(i));
    std::unique_ptr<TFile> file(TFile::Open(element->GetTitle(), "READ"));
    if (!file || file->IsZombie()) {
      std::cerr << "Error: cannot open input file " << element->GetTitle() << "\n";
      return 3;
    }
    TTree* tree = nullptr;
    file->GetObject(element->GetName(), tree);
    if (!tree) {
      std::cerr << "Error: missing input tree in " << element->GetTitle() << "\n";
      return 3;
    }
    if ((tree->GetBranch("trkpid.result") != nullptr) != hasTrackPid) {
      std::cerr << "Error: input list mixes files with and without trkpid.result. "
                << "Run these groups separately; mismatch in "
                << element->GetTitle() << "\n";
      return 3;
    }
    if (!hasTrackPid && !tree->GetBranch("trkmcsim")) {
      std::cerr << "Error: truth PID fallback requires trkmcsim in "
                << element->GetTitle() << "\n";
      return 3;
    }
  }

  const bool hasCpr = chain.GetBranch("trig_cpr_TrkDe_80m70p") != nullptr;
  const bool hasApr = chain.GetBranch("trig_apr_TrkDe_80m70p") != nullptr;
  
  if (hasCpr != hasApr) {
    std::cerr << "Error: input has only one of the two trigger branches.\n";
    return 3;
  }
  
  const bool hasTriggerBits = hasCpr;
  
  ROOT::RDataFrame d(chain);
  //auto dRange = d.Range(100000); // only if you want to run a subset of events. Must turn off multithreading to use this. 

  std::shared_ptr<ROOT::RDF::RNode> df = std::make_shared<ROOT::RDF::RNode>(d); 
  std::string outDir="../output_dir";//argv[optind++]; 
  std::string outTree="outTree";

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
  hists.push_back({"calo_E","calo_E",200,0,300}); // calorimeter hit energy deposition
  hists.push_back({"calo_dt","calo_dt",200,-10,10}); // calorimeter hit dt for e- hyp (?)
  hists.push_back({"calo_E_over_tracker_p","calo_E_over_tracker_p",200,0,1}); // calorimeter hit edep / trkfit momentum.

  std::vector<std::string> cachelist={"w"};

  std::transform(hists.begin(),hists.end(),std::back_inserter(cachelist),[](const ROOT::RDF::TH1DModel& histDef) { return histDef.fName.Data(); });

  ROOT::RDF::RResultPtr<TH1D> h;

  
  uint32_t nevents = df->Count().GetValue();
  
  std::string cut = "";
  // created as a heap variable... should be deleted automatically
  EventWide2025 a(df, track_Type, selection, hasTriggerBits);

  std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();

  
  std::string outFileSelectTreePrefix=outDir+"/" + track_Type + "_" + selection + "_" + output_name.c_str();
  std::string outFilePreselectHistPrefix=outDir+"/" + track_Type + "_" + "preselect_hist_" + selection + output_name.c_str();
  
  (a.*(dataFrameMap["all"]))->Snapshot(outTree,outFileSelectTreePrefix,branchList);


  std::time_t after_currentTime = std::time(nullptr);
  std::tm* after_localTime = std::localtime(&after_currentTime);
  char* after_timeString = std::asctime(after_localTime);
  
  std::cout << "The local end time after select tree is: " << after_timeString << std::endl;
  std::chrono::steady_clock::time_point end = std::chrono::steady_clock::now();
  auto elapsed_ms = std::chrono::duration_cast<std::chrono::milliseconds>(end - begin).count();
  if (elapsed_ms > 0) {
    std::cout << "\t\t" << elapsed_ms << " ms" << std::endl;
  } else {
    std::cout << "\t\t" << elapsed_ms << " ms, rate N/A" << std::endl;
  }
  auto report =  (a.*(dataFrameMap["all2"]))->Report();
  std::cout << "Selection pipeline finished." << std::endl;


  /*
  TFile *fout_hist_preselect = TFile::Open(outFilePreselectHistPrefix.c_str(), "RECREATE");
  if (!fout_hist_preselect || fout_hist_preselect->IsZombie()) {
    std::cerr << "Error: cannot create preselect histogram file " << outFilePreselectHistPrefix << std::endl;
  } else {
    try {
      // use cache once for all hists is better than calling Histo1D 20 times on the same node
      auto memptr = dataFrameMap.find("preselect");
      if (memptr == dataFrameMap.end()) {
	std::cerr << "Warning: preselect node not found in map; skipping preselect histograms.\n";
      } else {
	auto nodePtr = (a.*(memptr->second));
	if (!nodePtr) {
	  std::cerr << "Warning: EventWide2025 preselect RNode is null; skipping preselect histograms.\n";
	} else {
	  ROOT::RDF::RNode cache_preselect = nodePtr->Cache(cachelist);
	  for(const ROOT::RDF::TH1DModel& hdef : hists) {
	    try {
	      auto result = cache_preselect.Histo1D(hdef, hdef.fName.Data(), "w");
	      if (result) result->Write(hdef.fName);
	      else std::cerr << "Warning: null result for preselect hist " << hdef.fName.Data() << std::endl;
	    } catch (const std::exception& e) {
	      std::cerr << "Exception creating preselect hist " << hdef.fName.Data() << ": " << e.what() << std::endl;
	    }
	  }
	}
      }
    } catch (const std::exception& e) {
      std::cerr << "Exception while producing preselect histograms: " << e.what() << std::endl;
    }
    fout_hist_preselect->Close();
    delete fout_hist_preselect;
  }

  */


  std::string outname = "rdf_report_truth_PDG_" + selection + output_name;


  freopen(outname.c_str(), "w", stdout);
  report->Print();
  fclose(stdout);
  



std::time_t after_currentTime2 = std::time(nullptr);
  std::tm* after_localTime2 = std::localtime(&after_currentTime2);
  char* after_timeString2 = std::asctime(after_localTime2);

  std::cout << "\nThe local end time after is: " << after_timeString2 << std::endl;
  
  return 0;
  
}
  
    
    



 
