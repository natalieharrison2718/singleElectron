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
#include "EventWide.hh"
#include "TChain.h"
#include <map>
#include <cstdlib>
#include <ctime>
// Options
uint32_t nthreads=4; // on Natalie's laptop. More threads = more memory utilization. 

using namespace mu2e;

int main(int argc, char* argv[])
{
  
  gErrorIgnoreLevel = kError;
  
  std::string input(argv[1]);
  std::string output_name(argv[2]);
  std::string track_Type = "electron";
  std::string selection(argv[3]);

  std::string crvTimeSelection = "dt150";
  std::cout << "Input file is: " << input << std::endl;
  std::cout << "Selection is: " << selection << std::endl;
  
  // allows multipule threads; 
  //ROOT::EnableImplicitMT(nthreads);  // if you us Range, you must disable this
  
  std::map<std::string, std::shared_ptr<ROOT::RDF::RNode> EventWide::*> dataFrameMap;
  
  std::vector<std::string> branchList = {"trkfit_mom_R","trkfit_time","t0err","nactive","nhits","lh_maxr","lh_d0","lh_tandip","trkquality","fitcon","calo_E","calo_dt","calo_E_over_tracker_p","crvcoincs_reco","crvcoincs_mc","pdg_parent","pdg_child","event_num","event_subrun","sector_number"};

  dataFrameMap["all"]=&EventWide::df_lh_maxr;

  TChain chain("EventNtuple/ntuple");

  std::ifstream infile(input.c_str());
  std::string filename;

  while (std::getline(infile, filename)) {
    if (!filename.empty()) {
        chain.Add(filename.c_str());
    }
  }

  
  ROOT::RDataFrame d(chain);
  auto dRange = d.Range(100000); // only if you want to run a subset of events. Must turn off multithreading to use this. 

  std::shared_ptr<ROOT::RDF::RNode> df = std::make_shared<ROOT::RDF::RNode>(dRange); 
  std::string outDir="../output_dir";//argv[optind++]; 
  std::string outTree="outTree";
  
  uint32_t nevents = df->Count().GetValue();
  
  std::string cut = "";
  // created as a heap variable... should be deleted automatically
  EventWide a(df, track_Type, selection,crvTimeSelection);

  std::string outFileSelectTreePrefix=outDir+"/" + track_Type + "_" + selection + "_" + output_name.c_str();
  (a.*(dataFrameMap["all"]))->Snapshot(outTree,outFileSelectTreePrefix,branchList);
  
  //  (a.*(dataFrameMap["all"]))->Report();
  std::cout << "processed " << nevents << " events" << std::endl;

  
  return 0;
  
}
  
    
    



 
