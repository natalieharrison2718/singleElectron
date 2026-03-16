#include "TFile.h"
#include "Defines.hh"
#include "TH1F.h"
//#include "/Users/natalie/mu2e_2/cosmicRate/src/mu2e_namespace.hh"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TTreeReaderArray.h"
#include <iostream>
#include "ROOT/RVec.hxx"
#include "../src/mu2e_namespace.hh"
#include "TMath.h"
#include "TH2F.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include <iostream>
#include <fstream>
#include "TEfficiency.h"
#include <algorithm>
#include "SectorModuleBoundaries_2.hh"
using namespace std;
using namespace mu2e;

int main(int argc, char* argv[])
{

  
  std::string filein(argv[1]);
  std::string fileout(argv[2]);
  std::string crvTimeAlgo(argv[3]);
  std::string crvCuts(argv[4]);
  int cutoff(std::stoi(argv[5]));
  
  int crvTimeAlgo_index = -1;
  int crvCuts_index = -1;

  float p_min = 85.;
  float p_max = 1000.;
  
    // identify CRV timing cut algorithm                                                     
  std::string sectorDepdtCut = "sector";
  std::string standardCut = "standard";

  size_t found_sector = crvTimeAlgo.find(sectorDepdtCut);
  size_t found_standard = crvTimeAlgo.find(standardCut);
  if(found_sector!=std::string::npos){
    crvTimeAlgo_index = 1;
  }
  else if(found_standard!=std::string::npos){
    crvTimeAlgo_index = 2;
  }
    else {
    crvTimeAlgo_index = 2;
  }

  // identify level of cuts to use (no cuts on CRV coincidences, only start and end time cuts, all quality cuts)                                                                     
  std::string noCuts = "none";
  std::string timeCuts = "timeOnly";
  std::string qualityCuts = "all";
  std::string customCuts = "custom";
  
  size_t found_noCuts = crvCuts.find(noCuts);
  size_t found_timeCuts = crvCuts.find(timeCuts);
  size_t found_qualityCuts = crvCuts.find(qualityCuts);
  size_t found_custom = crvCuts.find(customCuts);
  
  if(found_qualityCuts!=std::string::npos){
    crvCuts_index =     3;
  }
  else if(found_timeCuts!=std::string::npos){
    crvCuts_index = 2;
  }
  else if(found_custom!=std::string::npos){
    crvCuts_index = 4;
  }
  else {
    crvCuts_index = 1;
  }

  
  int charactersToRemove = 5;

  if (fileout.size() >= charactersToRemove) {
    fileout.erase(fileout.size() - charactersToRemove, charactersToRemove);
  } else {
    fileout.clear();
  }

  std::string fileout_name = "crv_rates_" + fileout + ".root";
  std::string fileout_printname = "crv_rates_" + fileout + ".txt";
  
  ofstream print;
  print.open(fileout_printname.c_str());

  
  TFile *fin = TFile::Open(filein.c_str());

  TTreeReader myReader("outTree",fin);
  
  TTreeReaderValue<float> my_trkfit_mom_R(myReader,"trkfit_mom_R");
  TTreeReaderValue<float> my_trkfit_time(myReader,"trkfit_time");
  TTreeReaderValue<int> my_pdg_parent(myReader,"pdg_parent");
  TTreeReaderValue<int> my_pdg_child(myReader,"pdg_child");
  TTreeReaderValue<int> my_event_num(myReader,"event_num");
  TTreeReaderValue<int> my_event_subrun(myReader,"event_subrun");
  TTreeReaderValue<std::vector<mu2e::CrvHitInfoReco>> my_crvcoincs(myReader,"crvcoincs_reco");
  //TTreeReaderValue<int> my_crv_pass(myReader,"crv_pass");
  TTreeReaderValue<int> my_sector_number(myReader,"sector_number");
 

  TH1F *h_sector_number = new TH1F("h_sector_number","h_sector_number",26,-1,25);
  
  //////////////// plots for region without momentum cut /////////////////////////////////////
  TH1F *total_nevents_all_no_mom_cut = new TH1F("total_nevents_all_no_mom_cut","total_nevents_all_no_mom_cut",100,0,100);

  TH1F *total_nevents_all_below_thresh = new TH1F("total_nevents_all_below_thresh","total_nevents_all_below_thresh",100,0,100);
  
  TH1F *total_nevents_all_no_mom_cut_R = new TH1F("total_nevents_all_no_mom_cut_R","total_nevents_all_no_mom_cut_R",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_T = new TH1F("total_nevents_all_no_mom_cut_T","total_nevents_all_no_mom_cut_T",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_L = new TH1F("total_nevents_all_no_mom_cut_L","total_nevents_all_no_mom_cut_L",100,0,100);

  
  TH1F *total_nevents_all_no_mom_cut_veto =    new TH1F("total_nevents_all_no_mom_cut_veto","total_nevents_all_no_mom_cut_veto",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_veto_R =    new TH1F("total_nevents_all_no_mom_cut_veto_R","total_nevents_all_no_mom_cut_veto_R",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_L =    new TH1F("total_nevents_all_no_mom_cut_veto_L","total_nevents_all_no_mom_cut_veto_L",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_T =    new TH1F("total_nevents_all_no_mom_cut_veto_T","total_nevents_all_no_mom_cut_veto_T",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_E =    new TH1F("total_nevents_all_no_mom_cut_veto_E","total_nevents_all_no_mom_cut_veto_E",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_U =    new TH1F("total_nevents_all_no_mom_cut_veto_U","total_nevents_all_no_mom_cut_veto_U",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_D =    new TH1F("total_nevents_all_no_mom_cut_veto_D","total_nevents_all_no_mom_cut_veto_D",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_C =    new TH1F("total_nevents_all_no_mom_cut_veto_C","total_nevents_all_no_mom_cut_veto_C",100,0,100);
  
  TH1F *total_nevents_all_no_mom_cut_veto_T1 =    new TH1F("total_nevents_all_no_mom_cut_veto_T1","total_nevents_all_no_mom_cut_veto_T1",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_T2 =    new TH1F("total_nevents_all_no_mom_cut_veto_T2","total_nevents_all_no_mom_cut_veto_T2",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_T3 =    new TH1F("total_nevents_all_no_mom_cut_veto_T3","total_nevents_all_no_mom_cut_veto_T3",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_T4 =    new TH1F("total_nevents_all_no_mom_cut_veto_T4","total_nevents_all_no_mom_cut_veto_T4",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_T5 =    new TH1F("total_nevents_all_no_mom_cut_veto_T5","total_nevents_all_no_mom_cut_veto_T5",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_unveto_T1 =    new TH1F("total_nevents_all_no_mom_cut_unveto_T1","total_nevents_all_no_mom_cut_unveto_T1",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_T2 =    new TH1F("total_nevents_all_no_mom_cut_unveto_T2","total_nevents_all_no_mom_cut_unveto_T2",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_T3 =    new TH1F("total_nevents_all_no_mom_cut_unveto_T3","total_nevents_all_no_mom_cut_unveto_T3",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_T4 =    new TH1F("total_nevents_all_no_mom_cut_unveto_T4","total_nevents_all_no_mom_cut_unveto_T4",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_T5 =    new TH1F("total_nevents_all_no_mom_cut_unveto_T5","total_nevents_all_no_mom_cut_unveto_T5",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_unveto_T_total =    new TH1F("total_nevents_all_no_mom_cut_unveto_T_total","total_nevents_all_no_mom_cut_unveto_T_total",100,0,100);


  TH1F *total_nevents_all_no_mom_cut_invalid = new TH1F("total_nevents_all_no_mom_cut_invalid","total_nevents_all_no_mom_cut_invalid",100,0,100);


  TH1F *coinc_other_sector_R1 = new TH1F("coinc_other_sector_R1","coinc_other_sector_R1",26,-1,25);
  TH1F *coinc_other_sector_R3 =	new TH1F("coinc_other_sector_R3","coinc_other_sector_R3",26,-1,25);
  TH1F *coinc_other_sector_R4 =	new TH1F("coinc_other_sector_R4","coinc_other_sector_R4",26,-1,25);
  
  TH1F *total_nevents_all_no_mom_cut_veto_R1 =    new TH1F("total_nevents_all_no_mom_cut_veto_R1","total_nevents_all_no_mom_cut_veto_R1",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_R2 =    new TH1F("total_nevents_all_no_mom_cut_veto_R2","total_nevents_all_no_mom_cut_veto_R2",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_R3 =    new TH1F("total_nevents_all_no_mom_cut_veto_R3","total_nevents_all_no_mom_cut_veto_R3",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_R4 =    new TH1F("total_nevents_all_no_mom_cut_veto_R4","total_nevents_all_no_mom_cut_veto_R4",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_R5 =    new TH1F("total_nevents_all_no_mom_cut_veto_R5","total_nevents_all_no_mom_cut_veto_R5",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_R6 =    new TH1F("total_nevents_all_no_mom_cut_veto_R6","total_nevents_all_no_mom_cut_veto_R6",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_unveto_invalid =    new TH1F("total_nevents_all_no_mom_cut_unveto_invalid","total_nevents_all_no_mom_cut_unveto_invalid",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_R1 =    new TH1F("total_nevents_all_no_mom_cut_unveto_R1","total_nevents_all_no_mom_cut_unveto_R1",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_R2 =    new TH1F("total_nevents_all_no_mom_cut_unveto_R2","total_nevents_all_no_mom_cut_unveto_R2",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_R3 =    new TH1F("total_nevents_all_no_mom_cut_unveto_R3","total_nevents_all_no_mom_cut_unveto_R3",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_R4 =    new TH1F("total_nevents_all_no_mom_cut_unveto_R4","total_nevents_all_no_mom_cut_unveto_R4",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_R5 =    new TH1F("total_nevents_all_no_mom_cut_unveto_R5","total_nevents_all_no_mom_cut_unveto_R5",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_R6 =    new TH1F("total_nevents_all_no_mom_cut_unveto_R6","total_nevents_all_no_mom_cut_unveto_R6",100,0,100);


  TH1F *total_nevents_all_no_mom_cut_unveto_R_total =    new TH1F("total_nevents_all_no_mom_cut_unveto_R_total","total_nevents_all_no_mom_cut_unveto_R_total",100,0,100);

  
  TH1F *total_nevents_all_no_mom_cut_veto_L1 =    new TH1F("total_nevents_all_no_mom_cut_veto_L1","total_nevents_all_no_mom_cut_veto_L1",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_L2 =    new TH1F("total_nevents_all_no_mom_cut_veto_L2","total_nevents_all_no_mom_cut_veto_L2",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_L3 =    new TH1F("total_nevents_all_no_mom_cut_veto_L3","total_nevents_all_no_mom_cut_veto_L3",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_unveto_L1 =    new TH1F("total_nevents_all_no_mom_cut_unveto_L1","total_nevents_all_no_mom_cut_unveto_L1",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_L2 =    new TH1F("total_nevents_all_no_mom_cut_unveto_L2","total_nevents_all_no_mom_cut_unveto_L2",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_L3 =    new TH1F("total_nevents_all_no_mom_cut_unveto_L3","total_nevents_all_no_mom_cut_unveto_L3",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_unveto_L_total =    new TH1F("total_nevents_all_no_mom_cut_unveto_L_total","total_nevents_all_no_mom_cut_unveto_L_total",100,0,100);
  
  TH1F *total_nevents_all_no_mom_cut_veto_E1 =    new TH1F("total_nevents_all_no_mom_cut_veto_E1","total_nevents_all_no_mom_cut_veto_E1",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_veto_E2 =    new TH1F("total_nevents_all_no_mom_cut_veto_E2","total_nevents_all_no_mom_cut_veto_E2",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_unveto_E1 =    new TH1F("total_nevents_all_no_mom_cut_unveto_E1","total_nevents_all_no_mom_cut_unveto_E1",100,0,100);
  TH1F *total_nevents_all_no_mom_cut_unveto_E2 =    new TH1F("total_nevents_all_no_mom_cut_unveto_E2","total_nevents_all_no_mom_cut_unveto_E2",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_veto_U1 =    new TH1F("total_nevents_all_no_mom_cut_veto_U1","total_nevents_all_no_mom_cut_veto_U1",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_unveto_U1 =    new TH1F("total_nevents_all_no_mom_cut_unveto_U1","total_nevents_all_no_mom_cut_unveto_U1",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_U1 =    new TH1F("total_nevents_all_no_mom_cut_U1","total_nevents_all_no_mom_cut_U1",100,0,100);


   TH1F *total_nevents_all_no_mom_cut_veto_D1 =    new TH1F("total_nevents_all_no_mom_cut_veto_D1","total_nevents_all_no_mom_cut_veto_D1",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_unveto_D1 =    new TH1F("total_nevents_all_no_mom_cut_unveto_D1","total_nevents_all_no_mom_cut_unveto_D1",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_D1 =    new TH1F("total_nevents_all_no_mom_cut_D1","total_nevents_all_no_mom_cut_D1",100,0,100);

   TH1F *total_nevents_all_no_mom_cut_veto_C3 =    new TH1F("total_nevents_all_no_mom_cut_veto_C3","total_nevents_all_no_mom_cut_veto_C3",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_unveto_C3 =    new TH1F("total_nevents_all_no_mom_cut_unveto_C3","total_nevents_all_no_mom_cut_unveto_C3",100,0,100);

  TH1F *total_nevents_all_no_mom_cut_C3 =    new TH1F("total_nevents_all_no_mom_cut_C3","total_nevents_all_no_mom_cut_C3",100,0,100);

  
 TH1F *total_nevents_all_no_mom_cut_R1 = new TH1F("total_nevents_all_no_mom_cut_R1","total_nevents_all_no_mom_cut_R1",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_R2 = new TH1F("total_nevents_all_no_mom_cut_R2","total_nevents_all_no_mom_cut_R2",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_R3 = new TH1F("total_nevents_all_no_mom_cut_R3","total_nevents_all_no_mom_cut_R3",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_R4 = new TH1F("total_nevents_all_no_mom_cut_R4","total_nevents_all_no_mom_cut_R4",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_R5 = new TH1F("total_nevents_all_no_mom_cut_R5","total_nevents_all_no_mom_cut_R5",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_R6 = new TH1F("total_nevents_all_no_mom_cut_R6","total_nevents_all_no_mom_cut_R6",100,0,100);

 TH1F *total_nevents_all_no_mom_cut_T1 = new TH1F("total_nevents_all_no_mom_cut_T1","total_nevents_all_no_mom_cut_T1",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_T2 = new TH1F("total_nevents_all_no_mom_cut_T2","total_nevents_all_no_mom_cut_T2",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_T3 = new TH1F("total_nevents_all_no_mom_cut_T3","total_nevents_all_no_mom_cut_T3",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_T4 = new TH1F("total_nevents_all_no_mom_cut_T4","total_nevents_all_no_mom_cut_T4",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_T5 = new TH1F("total_nevents_all_no_mom_cut_T5","total_nevents_all_no_mom_cut_T5",100,0,100);

 
 TH1F *total_nevents_all_no_mom_cut_L1 = new TH1F("total_nevents_all_no_mom_cut_L1","total_nevents_all_no_mom_cut_L1",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_L2 = new TH1F("total_nevents_all_no_mom_cut_L2","total_nevents_all_no_mom_cut_L2",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_L3 = new TH1F("total_nevents_all_no_mom_cut_L3","total_nevents_all_no_mom_cut_L3",100,0,100);

 TH1F *total_nevents_all_no_mom_cut_E1 = new TH1F("total_nevents_all_no_mom_cut_E1","total_nevents_all_no_mom_cut_E1",100,0,100);
 TH1F *total_nevents_all_no_mom_cut_E2 = new TH1F("total_nevents_all_no_mom_cut_E2","total_nevents_all_no_mom_cut_E2",100,0,100);
  
  TH1F *total_nevents_all_no_mom_cut_unveto =  new TH1F("total_nevents_all_no_mom_cut_unveto","total_nevents_all_no_mom_cut_unveto",100,0,100);

  TH1F *total_nevents_summed_veto = new TH1F("total_nevents_summed_veto","total_nevents_summed_veto",100,0,100);

  TH1F *num_coinc_in_unvetoed_sectors = new TH1F("num_coinc_in_unvetoed_sectors","num_coinc_in_unvetoed_sectors",6,0,6);

  TH1F *h_match = new TH1F("h_match","h_match",3,-1,2);

  TH1F *h_no_match = new TH1F("h_no_match","h_no_match",26,-1,25);
  
  float thresholds[100];

  for (int i = 0; i < 100; i++)
    {
      thresholds[i] = ((float) (8 + i*1));
    }

  while(myReader.Next()){


     bool match = false;
    float trkfit_mom_R = *my_trkfit_mom_R;
    float trkfit_time = *my_trkfit_time;
    int pdg_parent = *my_pdg_parent;
    int pdg_child = *my_pdg_child;
    int event_num = *my_event_num;
    int event_subrun = *my_event_subrun;
    std::vector<mu2e::CrvHitInfoReco> crvcoincs = *my_crvcoincs;
    //int crv_pass = *my_crv_pass;
    int sector_number = *my_sector_number;
    
    bool considerEvent = false;
    int size = 0;

     if (crvcoincs.size() == 0)
      match = true;

     for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++) {

       bool passCoincCuts = false;
      bool passTimeCuts = false;

      
      mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(crvcoinc_index);

      if (crvCuts_index == 1 || crvCuts_index == 4)
        {
          passCoincCuts = true;
          passTimeCuts = true;
        }
      else if (crvCuts_index == 2)
        {
          passCoincCuts = true;
	  //          passTimeCuts = coinc_pass_crv_start_end_time_cut(crvcoinc);

	  passTimeCuts = true;
	  for (int i = 0; i < crvcoincs.size(); i++)
	    {
	      if (crvcoincs.at(i).timeStart > cutoff)
		{
		  passTimeCuts = false;
		}
	    }
	  

	}
      else if (crvCuts_index == 3)
        {
          passCoincCuts = coinc_pass_crv_quality_cut(crvcoinc);
          passTimeCuts = coinc_pass_crv_start_end_time_cut(crvcoinc);
        }
      
      
      if (passCoincCuts == true && passTimeCuts == true)
        size++;
    }

    if (size == crvcoincs.size())
      {
	considerEvent = true;
      }
   
    //    std::cout << "HERE0" << std::endl;
    
    if (trkfit_mom_R > p_min && trkfit_mom_R < p_max)
      {
	// first get PEsPerLayerPer Side and organize them in array. length always 4.

	if (considerEvent == true)
	  h_sector_number->Fill(sector_number);
	
	for (int threshold_index = 0; threshold_index < 100; threshold_index++)
	  {

	    int total_coincidence_pass = 0;
	    
	    float threshold = thresholds[threshold_index];
	    bool hasCoinc = false;

	    std::vector<int> coincSectorType = {};
	    
	    bool hasCoinc_w_T = false;
	    bool hasCoinc_w_R = false;
	    bool hasCoinc_w_L = false;
	    bool hasCoinc_w_U = false;
	    bool hasCoinc_w_E = false;
	    bool hasCoinc_w_D = false;
	    bool hasCoinc_w_C = false;

	    bool hasCoinc_w_T1 = false;
	    bool hasCoinc_w_T2 = false;
	    bool hasCoinc_w_T3 = false;
	    bool hasCoinc_w_T4 = false;
	    bool hasCoinc_w_T5 = false;

	    bool hasCoinc_w_R1 = false;
            bool hasCoinc_w_R2 = false;
            bool hasCoinc_w_R3 = false;
            bool hasCoinc_w_R4 = false;
            bool hasCoinc_w_R5 = false;
	    bool hasCoinc_w_R6 = false;

	    bool hasCoinc_w_L1 = false;
            bool hasCoinc_w_L2 = false;
            bool hasCoinc_w_L3 = false;
	    
	    bool hasCoinc_w_E1 = false;
	    bool hasCoinc_w_E2 = false;
	    
            bool hasCoinc_w_U1 = false;

	    bool hasCoinc_w_D1 = false;
            bool hasCoinc_w_D2 = false;
            bool hasCoinc_w_D3 = false;
            bool hasCoinc_w_D4 = false;

	    bool hasCoinc_w_C1 = false;
            bool hasCoinc_w_C2 = false;
            bool hasCoinc_w_C3 = false;
            bool hasCoinc_w_C4 = false;

	    
	    bool hasR1 = false;
	    bool hasR2 = false;
	    bool hasR3 = false;
	    bool hasR4 = false;
	    bool hasR5 = false;
	    bool hasR6 = false;

	    
	    bool hasT1 = false;
            bool hasT2 = false;
            bool hasT3 = false;
            bool hasT4 = false;
            bool hasT5 = false;
	    
	    bool hasL1 = false;
            bool hasL2 = false;
            bool hasL3 = false;

	    bool hasE1 = false;
            bool hasE2 = false;
	    bool passQuality = false;

	    if (crvCuts_index <4)
	      {
		passQuality = true;
	      }
	    bool passCRV = true;
	    
	    if (crvcoincs.size() == 0)
	      {
		hasCoinc = false;

		hasCoinc_w_T = false;
		hasCoinc_w_R = false;
		hasCoinc_w_L = false;
		hasCoinc_w_U = false;
		hasCoinc_w_E = false;
		hasCoinc_w_D = false;
		hasCoinc_w_C = false;

		hasCoinc_w_T1 = false;
		hasCoinc_w_T2 = false;
		hasCoinc_w_T3 = false;
		hasCoinc_w_T4 = false;
		hasCoinc_w_T5 = false;

		hasCoinc_w_R1 = false;
		hasCoinc_w_R2 = false;
                hasCoinc_w_R3 = false;
		hasCoinc_w_R4 = false;
                hasCoinc_w_R5 = false;
		hasCoinc_w_R6 = false;

		hasCoinc_w_L1 = false;
                hasCoinc_w_L2 = false;
                hasCoinc_w_L3 = false;
		
		hasCoinc_w_E1 = false;
		hasCoinc_w_E2 = false;

		hasCoinc_w_U1 = false;

		hasCoinc_w_D1 = false;
		hasCoinc_w_D2 = false;
                hasCoinc_w_D3 = false;
                hasCoinc_w_D4 = false;

		hasCoinc_w_C1 = false;
                hasCoinc_w_C2 = false;
                hasCoinc_w_C3 = false;
                hasCoinc_w_C4 = false;

	      }
	    	    

	    /*
	    std::sort(crvcoincs.begin(), crvcoincs.end(),[trkfit_time](mu2e::CrvHitInfoReco crvcoinc_a, mu2e::CrvHitInfoReco crvcoinc_b) {
	      return TMath::Abs((trkfit_time - crvcoinc_a.time) - 48.2) < TMath::Abs((trkfit_time - crvcoinc_b.time) - 48.2);
	    });
	    */

	    if (crvcoincs.size() > 0)
	      {
		
		mu2e::CrvHitInfoReco crvcoinc = trigger_coincidence_sort(crvcoincs,trkfit_time);

		float min_dT = trkfit_time - crvcoincs.at(0).time;

		if (crvTimeAlgo_index == 1)
		  {
		    passCRV =  pass_sector_crv_time_cut(crvcoincs, trkfit_time);
		  }
		else
		  {
		    passCRV = pass_sector_crv_time_cut_standard(crvcoincs,trkfit_time);
		  }
		//bool passQuality = false;
		if (crvCuts_index == 4)
		  {
		    int num_pass = 0;
		    for(int i = 0; i < crvcoincs.size(); i++)
		    {
		      mu2e::CrvHitInfoReco crvcoinc_i = crvcoincs.at(i);
			//if (coinc_pass_crv_quality_cut2(crvcoinc) == true)
			if (crvcoinc_i.timeStart>420&&crvcoinc_i.timeEnd < 1700)
			  {
			    num_pass++;
			    
			  }
		    }
		    if (num_pass == crvcoincs.size())
		      {
			passQuality = true;
		      }
		  }
			


			/*

		if (crvcoinc.sectorType == 3)
		   {
		     if (crvcoinc.angle < 0)
		       {
			 if (crvcoinc.pos.Z() < -5727.1)
			   {
			     if (min_dT > 15 && min_dT < 96)
			       {
				 passCRV = false;
				 
			       }
			   }
			 else if (crvcoinc.pos.Z() >= - 5727.1 && crvcoinc.pos.Z() < 1500)
			   {
			     if (min_dT > 6 && min_dT < 133)
			       {
				 passCRV = false;
			       }
			   }
			 else if (crvcoinc.pos.Z() > 1500)
			   {
			     if(min_dT > 6 && min_dT < 196)
			       {
				 passCRV = false;
			       }
			   }
		       }
		     
		     else
		       {
			 if (crvcoinc.pos.Z() < -5727.1)
			   {
			     if (min_dT > 22 && min_dT < 70)
			       {
				 passCRV = false;
			       }
			   }
			 else if (crvcoinc.pos.Z() >= - 5727.1 && crvcoinc.pos.Z() < 1500)
			   {
			     if (min_dT > 8 && min_dT < 134)
			       {
				 passCRV = false;
			       }
			   }
			 else if (crvcoinc.pos.Z() > 1500)
			   {
			     if (min_dT > 6 && min_dT < 220)
			       {
				 passCRV = false;
			       }
			   }
			 
		       }
		     
		   }
		 else if (crvcoinc.sectorType == 1)
		   {
		     if (crvcoinc.angle > 0)
		       {
			 if (crvcoinc.pos.Z() < -6300)
			   {
			     if (min_dT > 20 && min_dT < 94)
			       {
				 passCRV = false;
			       }
			   }
			 else if (crvcoinc.pos.Z() > -6300 && crvcoinc.pos.Z() < 1500)
			   {
			     if (min_dT > 5 && min_dT < 110)
			       {
				 passCRV = false;
			       }
			   }
			 else if (crvcoinc.pos.Z() > 1500)
			   {
			     if (min_dT > 5 && min_dT < 150)
			       {
				 passCRV = false;
			       }
			   }
		       }
		     
		     else
		       {
			 if (crvcoinc.pos.Z() < -6300)
			   {
			     if (min_dT > 14 && min_dT < 90)
			       {
				 passCRV = false;
			       }
			   }
			 else if (crvcoinc.pos.Z() >= -6300 && crvcoinc.pos.Z() < 1500)
			   {
			     if (min_dT > -5 && min_dT < 131)
			       {
				 passCRV = false;
			       }
			   }
			 else if (crvcoinc.pos.Z() >= 1500)
			   {
			     if (min_dT > -5 && min_dT < 150)
			       {
				 passCRV = false;
			       }
			   }
			 
		       }
		   }
		 else if (crvcoinc.sectorType == 2)
		   if (crvcoinc.angle < 0)
		     {
		       if (crvcoinc.pos.Z() < -6300)
			 {
			   if (min_dT > 20 && min_dT < 75)
			     {
			       passCRV = false;
			     }
			 }
		       
		       
		       else if (crvcoinc.pos.Z() >= -6300 && crvcoinc.pos.Z() < 1500)
			 {
			   if (min_dT > 8 && min_dT < 110)
			     {
			       passCRV = false;
			     }
			 }
		       else if (crvcoinc.pos.Z() > 1500)
			 {
			   if (min_dT > 8 && min_dT < 146)
			     {
			       passCRV = false;
			     }
			 }
		     }

		 else
		   {
		     if (crvcoinc.pos.Z() < -6300)
		       {
			 if (min_dT > 35 && min_dT < 65)
			   {
			     passCRV = false;
			   }
		       }
		     else
		       {
			 if (min_dT > 18 && min_dT < 122)
			   {
			     passCRV = false;
			   }
		       }
		   }
		 
		 else if (crvcoinc.sectorType ==4 || crvcoinc.sectorType == 5)
		   {
		     if (crvcoinc.angle > 0)
		       {
			 if (min_dT > 5 && min_dT < 90)
			   {
			     passCRV = false;
			   }
		       }
		     else
		       {
			 if (min_dT > -5 && min_dT < 122)
			   {
			     passCRV = false;
			   }
		       }
		   }
		 else if (crvcoinc.sectorType > 5)
		   {
		     if (min_dT > -5 && min_dT < 150)
		       {
			 passCRV = false;
		       }
		   }
		*/

		std::map<std::array<float, 4>, std::array<float, 4>> PEsInSides = find_PEsPerLayer(crvcoinc);

		// Get the single entry via the first iterator
		auto it = PEsInSides.begin();
		
		std::array<float, 4> PEsInSide0 = it->first;   // key
		std::array<float, 4> PEsInSide1 = it->second;  // value
		
		std::sort(PEsInSide0.begin(), PEsInSide0.end());
		std::sort(PEsInSide1.begin(), PEsInSide1.end());

		
		
		
		float z = crvcoinc.pos.Z();
		float y = crvcoinc.pos.Y();
		float x = crvcoinc.pos.X();
		
		if (crvcoinc.sectorType == 1) // R                                                                                      
                {

		  if ((PEsInSide0[1] > threshold || PEsInSide1[1] > threshold))
                    {
                      coincSectorType.push_back(1);
	    
	    
		      if (crvcoinc.sectorType == 1 && x > SectorBoundary::S0_xmin() && x < SectorBoundary::S0_xmax() && y > SectorBoundary::S0_ymin() && y < SectorBoundary::S0_ymax() && z > SectorBoundary::S0_zmin() && z < SectorBoundary::S0_zmax())
			{
			  hasCoinc_w_R1 = true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 1 && x > SectorBoundary::S1_xmin() && x < SectorBoundary::S1_xmax() && y > SectorBoundary::S1_ymin() && y < SectorBoundary::S1_ymax() && z > SectorBoundary::S1_zmin() && z < SectorBoundary::S1_zmax())
			{
			  hasCoinc_w_R2 = true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 1 && x > SectorBoundary::S2_xmin() && x < SectorBoundary::S2_xmax() && y > SectorBoundary::S2_ymin() && y < SectorBoundary::S2_ymax() && z > SectorBoundary::S2_zmin() && z < SectorBoundary::S2_zmax())
			{
			  hasCoinc_w_R3	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 1 && x > SectorBoundary::S3_xmin() && x < SectorBoundary::S3_xmax() && y > SectorBoundary::S3_ymin() && y < SectorBoundary::S3_ymax() && z > SectorBoundary::S3_zmin() && z < SectorBoundary::S3_zmax())
			{
			  hasCoinc_w_R4	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 1 && x > SectorBoundary::S4_xmin() && x < SectorBoundary::S4_xmax() && y > SectorBoundary::S4_ymin() && y < SectorBoundary::S4_ymax() && z > SectorBoundary::S4_zmin() && z < SectorBoundary::S4_zmax())
			{
			  hasCoinc_w_R5	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 1 && x > SectorBoundary::S5_xmin() && x < SectorBoundary::S5_xmax() && y > SectorBoundary::S5_ymin() && y < SectorBoundary::S5_ymax() && z > SectorBoundary::S5_zmin() && z < SectorBoundary::S5_zmax())
			{
			  hasCoinc_w_R6	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		    }
		}

	     else if (crvcoinc.sectorType == 2) //                                                                                   
                {
		  if ((PEsInSide0[1] > threshold || PEsInSide1[1] > threshold))
                    {
                      coincSectorType.push_back(2);
		      if (crvcoinc.sectorType == 2 && x > SectorBoundary::S6_xmin() && x < SectorBoundary::S6_xmax() && y > SectorBoundary::S6_ymin() && y < SectorBoundary::S6_ymax() && z > SectorBoundary::S6_zmin() && z < SectorBoundary::S6_zmax())
			{
			  hasCoinc_w_L1	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 2 && x > SectorBoundary::S7_xmin() && x < SectorBoundary::S7_xmax() && y > SectorBoundary::S7_ymin() && y < SectorBoundary::S7_ymax() && z > SectorBoundary::S7_zmin() && z < SectorBoundary::S7_zmax())
			{
			  hasCoinc_w_L2	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 2 && x > SectorBoundary::S8_xmin() && x < SectorBoundary::S8_xmax() && y > SectorBoundary::S8_ymin() && y < SectorBoundary::S8_ymax() && z > SectorBoundary::S8_zmin() && z < SectorBoundary::S8_zmax())
			{
			  hasCoinc_w_L3	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		    }
		}
	     else if (crvcoinc.sectorType == 3)
                {
		  if (x > SectorBoundary::S9_xmin() && x < SectorBoundary::S9_xmax() && y > SectorBoundary::S9_ymin() && y < SectorBoundary::S9_ymax() && z > SectorBoundary::S9_zmin() && z < SectorBoundary::S9_zmax())
		    {
		      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
                        {
		      
			  hasCoinc_w_T1	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			  coincSectorType.push_back(3);
			}
		    }
		  else
		    {
		      if ((PEsInSide0[1] > threshold || PEsInSide1[1] > threshold))
                        {
			  coincSectorType.push_back(3);
			  if (crvcoinc.sectorType == 3 && x > SectorBoundary::S10_xmin() && x < SectorBoundary::S10_xmax() && y > SectorBoundary::S10_ymin() && y < SectorBoundary::S10_ymax() && z > SectorBoundary::S10_zmin() && z < SectorBoundary::S10_zmax())
			    {
			      hasCoinc_w_T2	= true;
			      hasCoinc = true;
			      total_coincidence_pass++;
			    }
			  if (crvcoinc.sectorType == 3 && x > SectorBoundary::S11_xmin() && x < SectorBoundary::S11_xmax() && y > SectorBoundary::S11_ymin() && y < SectorBoundary::S11_ymax() && z > SectorBoundary::S11_zmin() && z < SectorBoundary::S11_zmax())
			    {
			      hasCoinc_w_T3	= true;
			      hasCoinc = true;
			      total_coincidence_pass++;
			    }
			  if (crvcoinc.sectorType == 3 && x > SectorBoundary::S12_xmin() && x < SectorBoundary::S12_xmax() && y > SectorBoundary::S12_ymin() && y < SectorBoundary::S12_ymax() && z > SectorBoundary::S12_zmin() && z < SectorBoundary::S12_zmax())
			    {
			      hasCoinc_w_T4	= true;
			      hasCoinc = true;
			      total_coincidence_pass++;
			    }
			  if (crvcoinc.sectorType == 3 && x > SectorBoundary::S13_xmin() && x < SectorBoundary::S13_xmax() && y > SectorBoundary::S13_ymin() && y < SectorBoundary::S13_ymax() && z > SectorBoundary::S13_zmin() && z < SectorBoundary::S13_zmax())
			    {
			      total_coincidence_pass++;
			      hasCoinc = true;
			      hasCoinc_w_T5	= true;
			    }
			}
		    }
		}
	     else if (crvcoinc.sectorType == 4)
                {

		  if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
                    {
                      coincSectorType.push_back(4);
		      
		      if (crvcoinc.sectorType == 4 && x > SectorBoundary::S14_xmin() && x < SectorBoundary::S14_xmax() && y > SectorBoundary::S14_ymin() && y < SectorBoundary::S14_ymax() && z > SectorBoundary::S14_zmin() && z < SectorBoundary::S14_zmax())
			{
			  hasCoinc_w_E1	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 4 && x > SectorBoundary::S15_xmin() && x < SectorBoundary::S15_xmax() && y > SectorBoundary::S15_ymin() && y < SectorBoundary::S15_ymax() && z > SectorBoundary::S15_zmin() && z < SectorBoundary::S15_zmax())
			{
			  hasCoinc_w_E2	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		    }
		}
	     else if (crvcoinc.sectorType == 5)
                {



                  if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
                    {
		      coincSectorType.push_back(5);
		 
	    
		      if (crvcoinc.sectorType == 5 && x > SectorBoundary::S16_xmin() && x < SectorBoundary::S16_xmax() && y > SectorBoundary::S16_ymin() && y < SectorBoundary::S16_ymax() && z > SectorBoundary::S16_zmin() && z < SectorBoundary::S16_zmax())
			{
			  hasCoinc_w_U1	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		    }
		}
	     else if (crvcoinc.sectorType == 6)
                {
                  if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
                    {

                      coincSectorType.push_back(6);
		      if (crvcoinc.sectorType == 6 && x > SectorBoundary::S17_xmin() && x < SectorBoundary::S17_xmax() && y > SectorBoundary::S17_ymin() && y < SectorBoundary::S17_ymax() && z > SectorBoundary::S17_zmin() && z < SectorBoundary::S17_zmax())
			{
			  hasCoinc_w_D1	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 6 && x > SectorBoundary::S18_xmin() && x < SectorBoundary::S18_xmax() && y > SectorBoundary::S18_ymin() && y < SectorBoundary::S18_ymax() && z > SectorBoundary::S18_zmin() && z < SectorBoundary::S18_zmax())
			{
			  hasCoinc_w_D2	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 6 && x > SectorBoundary::S19_xmin() && x < SectorBoundary::S19_xmax() && y > SectorBoundary::S19_ymin() && y < SectorBoundary::S19_ymax() && z > SectorBoundary::S19_zmin() && z < SectorBoundary::S19_zmax())
			{
			  hasCoinc_w_D3	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 6 && x > SectorBoundary::S20_xmin() && x < SectorBoundary::S20_xmax() && y > SectorBoundary::S20_ymin() && y < SectorBoundary::S20_ymax() && z > SectorBoundary::S20_zmin() && z < SectorBoundary::S20_zmax())
			{
			  hasCoinc_w_D4	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		    }
		}
	     else if (crvcoinc.sectorType == 9)
                {
                  if ((PEsInSide0[1] > threshold || PEsInSide1[1] > threshold))
                    {
                      coincSectorType.push_back(9);
		      if (crvcoinc.sectorType == 9 && x > SectorBoundary::S21_xmin() && x < SectorBoundary::S21_xmax() && y > SectorBoundary::S21_ymin() && y < SectorBoundary::S21_ymax() && z > SectorBoundary::S21_zmin() && z < SectorBoundary::S21_zmax())
			{
			  hasCoinc_w_C1	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 9 && x > SectorBoundary::S22_xmin() && x < SectorBoundary::S22_xmax() && y > SectorBoundary::S22_ymin() && y < SectorBoundary::S22_ymax() && z > SectorBoundary::S22_zmin() && z < SectorBoundary::S22_zmax())
			{
			  hasCoinc_w_C2	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 9 && x > SectorBoundary::S23_xmin() && x < SectorBoundary::S23_xmax() && y > SectorBoundary::S23_ymin() && y < SectorBoundary::S23_ymax() && z > SectorBoundary::S23_zmin() && z < SectorBoundary::S23_zmax())
			{
			  hasCoinc_w_C3	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		      if (crvcoinc.sectorType == 9 && x > SectorBoundary::S24_xmin() && x < SectorBoundary::S24_xmax() && y > SectorBoundary::S24_ymin() && y < SectorBoundary::S24_ymax() && z > SectorBoundary::S24_zmin() && z < SectorBoundary::S24_zmax())
			{
			  hasCoinc_w_C4	= true;
			  hasCoinc = true;
			  total_coincidence_pass++;
			}
		    }
		}
	      }



	    if (passQuality && hasCoinc == true && considerEvent == true && passCRV == false)
	      {
		total_nevents_all_no_mom_cut_veto->Fill(threshold);
	      }
	    else if ((hasCoinc == false && considerEvent == true) || (passCRV == true && considerEvent == true))
	      {
		if (passQuality && hasCoinc == false && considerEvent == true && passCRV == false)
		  {
		    total_nevents_all_below_thresh->Fill(threshold);
		  }
		total_nevents_all_no_mom_cut_unveto->Fill(threshold);
	      }
	    
	    if (hasCoinc_w_R1 == true  || hasCoinc_w_R2 == true || hasCoinc_w_R3 == true || hasCoinc_w_R4 == true || hasCoinc_w_R5 == true || hasCoinc_w_R6 == true )
	      {
		hasCoinc_w_R = true;
	      }
	    
	    if (hasCoinc_w_L1 == true || hasCoinc_w_L2 == true || hasCoinc_w_L3 == true)
	      {
		hasCoinc_w_L = true;
	      }
	    
	    if (hasCoinc_w_T1 == true  || hasCoinc_w_T2 == true || hasCoinc_w_T3 == true || hasCoinc_w_T4 == true || hasCoinc_w_T5 == true)
	      {
		hasCoinc_w_T = true;
	      }
	    
	    if (hasCoinc_w_E1 == true || hasCoinc_w_E2 == true)
	      {
		hasCoinc_w_E = true;
	      }
	    
	    if (hasCoinc_w_U1 == true)
	      {
		hasCoinc_w_U = true;
	      }
	    
	    if (hasCoinc_w_D1 == true || hasCoinc_w_D2 == true || hasCoinc_w_D3 == true || hasCoinc_w_D4 == true)
	      {
		 hasCoinc_w_D = true;
	      }
	    
	     if (hasCoinc_w_C1 == true || hasCoinc_w_C2 == true || hasCoinc_w_C3 == true || hasCoinc_w_C4 == true)
	       {
		 hasCoinc_w_C = true;
	       }
	     
	     if (hasCoinc_w_R == true && passCRV == false && considerEvent == true)
	       {
		 total_nevents_all_no_mom_cut_veto_R->Fill(threshold);
	       }
	     
	     if (hasCoinc_w_L == true && passCRV == false && considerEvent == true)
	       { 
		 total_nevents_all_no_mom_cut_veto_L->Fill(threshold);
	       }
	     
	     if (hasCoinc_w_T == true && passCRV == false && considerEvent == true)
	       { 
		 total_nevents_all_no_mom_cut_veto_T->Fill(threshold);
	       }
	     
	     if (passCRV == false && considerEvent == true && (hasCoinc_w_T1 || hasCoinc_w_T2 || hasCoinc_w_T3 || hasCoinc_w_T4 || hasCoinc_w_T5 || hasCoinc_w_R1 || hasCoinc_w_R2 || hasCoinc_w_R3 || hasCoinc_w_R4 || hasCoinc_w_R5 || hasCoinc_w_R6 || hasCoinc_w_L1 || hasCoinc_w_L2 || hasCoinc_w_L3 || hasCoinc_w_E1 || hasCoinc_w_E2 || hasCoinc_w_U1 || hasCoinc_w_D1 || hasCoinc_w_D2 || hasCoinc_w_D3 || hasCoinc_w_D4 || hasCoinc_w_C1 || hasCoinc_w_C2 || hasCoinc_w_C3 || hasCoinc_w_C4 ))
	       {
		 total_nevents_summed_veto->Fill(threshold);
	       }
	     /*
	       if (hasCoinc == true && considerEvent == true && passCRV == false)
              {
                total_nevents_all_no_mom_cut_veto->Fill(threshold);
              }
            else if ((hasCoinc == false && considerEvent == true) || (passCRV == true && consid\
	    erEvent == true))
              {
                total_nevents_all_no_mom_cut_unveto->Fill(threshold);
              }
	    */
	    
	      if (hasCoinc_w_T1 == true && passCRV == false && considerEvent == true && sector_number==9)
		{
		  total_nevents_all_no_mom_cut_veto_T1->Fill(threshold);
		}
	      else if ((hasCoinc_w_T1 == false && considerEvent == true && sector_number==9) || (sector_number==9 && passCRV == true && considerEvent == true))
		{
		  //if (threshold==8)
		  // std::cout << "T1 unveto event num: " << event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass << std::endl;
		  total_nevents_all_no_mom_cut_unveto_T1->Fill(threshold);
		  if (threshold==8)
		    {
		      num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		      //  if (total_coincidence_pass == 0)
		      //	std::cout << "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun << std::endl;
		      
		    }
		}
	      
	      if (hasCoinc_w_T2 == true && passCRV == false && considerEvent == true && sector_number==10)
		{
		  total_nevents_all_no_mom_cut_veto_T2->Fill(threshold);
		}
	      else if ((hasCoinc_w_T2 == false && considerEvent == true && sector_number==10) || (sector_number==10 && passCRV == true && considerEvent == true))
		{
		  if (threshold==8)
		    std::cout << "T2 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
		  total_nevents_all_no_mom_cut_unveto_T2->Fill(threshold);
		  if (threshold==8)
		    {
		      num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		      if (total_coincidence_pass == 0)
			std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    }
		}
	      
	      if (hasCoinc_w_T3 == true && passCRV == false && considerEvent == true && sector_number==11)
		{
		  total_nevents_all_no_mom_cut_veto_T3->Fill(threshold);
		}
	      else if ((hasCoinc_w_T3 == false && considerEvent == true && sector_number==11) || (sector_number==11 && passCRV == true && considerEvent == true))
		{
		  if (threshold==8)
		    std::cout << "T3 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
		  total_nevents_all_no_mom_cut_unveto_T3->Fill(threshold);
		  if (threshold==8)
		    {
		      if (total_coincidence_pass == 0)
			std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		      num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		    }
		}
	      
	      if (hasCoinc_w_T4 == true && passCRV == false && considerEvent == true && sector_number==12)
		{
		  total_nevents_all_no_mom_cut_veto_T4->Fill(threshold);
		}
	      else if ((hasCoinc_w_T4 == false && considerEvent == true && sector_number==12) || (sector_number==12 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "T4 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_T4->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;

		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }


	    if (hasCoinc_w_T5 == true && passCRV == false && considerEvent == true && sector_number==13)
              {
                total_nevents_all_no_mom_cut_veto_T5->Fill(threshold);
              }
	    else if ((hasCoinc_w_T5 == false && considerEvent == true && sector_number==13) || (sector_number==13 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		std::cout << "T5 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_T5->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		  num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }

	    if (((hasCoinc_w_T1 == false && hasCoinc_w_T2 == false && hasCoinc_w_T3 == false && hasCoinc_w_T3 == false && hasCoinc_w_T4 == false && hasCoinc_w_T5 == false) && considerEvent == true && (sector_number == 9 || sector_number == 10 || sector_number == 11 || sector_number == 12 || sector_number == 13)) || ((sector_number == 9 || sector_number == 10 || sector_number == 11 || sector_number == 12 || sector_number ==	13) && passCRV == true && considerEvent == true))
	      total_nevents_all_no_mom_cut_unveto_T_total->Fill(threshold);

	    if (sector_number == -1 && passCRV == true && considerEvent == true)
	      {
		total_nevents_all_no_mom_cut_unveto_invalid->Fill(threshold);
		if (threshold==8)
                  num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
	      }

	    if (hasCoinc_w_R1 == true && passCRV == false && considerEvent == true && sector_number==0)
              {
                 total_nevents_all_no_mom_cut_veto_R1->Fill(threshold);
              }
	    else if ((hasCoinc_w_R1 == false && considerEvent == true && sector_number==0) || (sector_number==0 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "R1 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_R1->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;

		  num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }

	    if (hasCoinc_w_R2 == true && passCRV == false && considerEvent == true && sector_number ==1)
              {
                total_nevents_all_no_mom_cut_veto_R2->Fill(threshold);
              }
	    else if ((hasCoinc_w_R2 == false && considerEvent == true && sector_number==1) || (sector_number ==1  && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "R2 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_R2->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }

	    if (hasCoinc_w_R3 == true && passCRV == false && considerEvent == true && sector_number ==2)
              {
                total_nevents_all_no_mom_cut_veto_R3->Fill(threshold);
              }
	    else if ((hasCoinc_w_R3 == false && considerEvent == true && sector_number==2) || (sector_number==2 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "R3 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_R3->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }


	    if (hasCoinc_w_R4 == true && passCRV == false && considerEvent == true && sector_number == 3)
              {
                total_nevents_all_no_mom_cut_veto_R4->Fill(threshold);
              }
	    else if ((hasCoinc_w_R4 == false && considerEvent == true && sector_number==3) || (sector_number == 3 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "R4 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_R4->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }

	    if (hasCoinc_w_R5 == true && passCRV == false && considerEvent == true && sector_number == 4)
              {
                total_nevents_all_no_mom_cut_veto_R5->Fill(threshold);
              }
	    else if ((hasCoinc_w_R5 == false && considerEvent == true && sector_number==4) || (sector_number == 4 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "R5 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_R5->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }


            if (hasCoinc_w_R6 == true && passCRV == false && considerEvent == true && sector_number == 5)
              {
                total_nevents_all_no_mom_cut_veto_R6->Fill(threshold);
              }
	    else if ((hasCoinc_w_R6 == false && considerEvent == true && sector_number ==5 ) || (sector_number == 5 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "R6 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_R6->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }
	    
	    if (((hasCoinc_w_R1 == false && hasCoinc_w_R2 == false && hasCoinc_w_R3 == false && hasCoinc_w_R3 == false && hasCoinc_w_R4 == false && hasCoinc_w_R5 == false && hasCoinc_w_R6 == false) && considerEvent == true && (sector_number == 0 || sector_number == 1 || sector_number == 2 || sector_number == 3 || sector_number == 4 || sector_number == 5)) || ((sector_number == 0 || sector_number == 1 || sector_number == 2 || sector_number == 3 || sector_number == 4 || sector_number == 5) && passCRV ==	true &&	considerEvent == true))
              total_nevents_all_no_mom_cut_unveto_R_total->Fill(threshold);


            if (hasCoinc_w_L1 == true && passCRV == false && considerEvent == true && sector_number == 6)
              {
                total_nevents_all_no_mom_cut_veto_L1->Fill(threshold);
              }
	    else if ((hasCoinc_w_L1 == false && considerEvent == true && sector_number==6) || (sector_number == 6 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "L1 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_L1->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }
	    
            if (hasCoinc_w_L2 == true && passCRV == false && considerEvent == true && sector_number == 7)
              {
                total_nevents_all_no_mom_cut_veto_L2->Fill(threshold);
              }
	    else if ((hasCoinc_w_L2 == false && considerEvent == true && sector_number == 7) || (sector_number == 7 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "L2 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_L2->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }

	    if (((hasCoinc_w_L1 == false && hasCoinc_w_L2 == false && hasCoinc_w_L3 == false) && considerEvent == true && (sector_number == 6 || sector_number == 7 || sector_number == 8)) || ((sector_number == 6 || sector_number == 7 || sector_number == 8) && passCRV ==	true &&	considerEvent == true))
              total_nevents_all_no_mom_cut_unveto_L_total->Fill(threshold);

	    
            if (hasCoinc_w_L3 == true && passCRV == false && considerEvent == true && sector_number == 8)
              {
                total_nevents_all_no_mom_cut_veto_L3->Fill(threshold);
              }
	    else if ((hasCoinc_w_L3 == false && considerEvent == true && sector_number == 8) || (sector_number == 8 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "L3 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_L3->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;

		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }
	    
	    
	    if (hasCoinc_w_E == true && passCRV == false && considerEvent == true)
	      { 
                total_nevents_all_no_mom_cut_veto_E->Fill(threshold);
              }
	    
	    if (hasCoinc_w_E1 == true && passCRV == false && considerEvent == true &&sector_number == 15)
              {
                total_nevents_all_no_mom_cut_veto_E1->Fill(threshold);
              }
	    else if ((hasCoinc_w_E1 == false && considerEvent == true && sector_number==15) || (sector_number == 15 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "E1 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_E1->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }

	    
	    
	    if (hasCoinc_w_E2 == true && passCRV == false && considerEvent == true && sector_number == 15)
              {
                total_nevents_all_no_mom_cut_veto_E2->Fill(threshold);
              }
	    else if ((hasCoinc_w_E2 == false && considerEvent == true && sector_number == 15) || (sector_number == 15 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "E2 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
               	total_nevents_all_no_mom_cut_unveto_E2->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }

	    
	    
	    if (hasCoinc_w_U == true && passCRV == false && considerEvent == true)
	      { 
                total_nevents_all_no_mom_cut_veto_U->Fill(threshold);
              }

	    if (hasCoinc_w_U1 == true && passCRV == false && considerEvent == true &&sector_number == 16)
              {
                total_nevents_all_no_mom_cut_veto_U1->Fill(threshold);
              }
	    else if ((hasCoinc_w_U1 == false && considerEvent == true && sector_number==16) || (sector_number == 16 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "U1 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_U1->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }	    
	    
	    if (hasCoinc_w_D == true && passCRV == false && considerEvent == true)
	      { 
                total_nevents_all_no_mom_cut_veto_D->Fill(threshold);
              }

	    if (hasCoinc_w_D1 == true && passCRV == false && considerEvent == true &&sector_number == 17)
              {
               	total_nevents_all_no_mom_cut_veto_D1->Fill(threshold);
              }
            else if ((hasCoinc_w_D1 == false && considerEvent == true && sector_number==17) || (sector_number == 17 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "D1 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
                total_nevents_all_no_mom_cut_unveto_D1->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }

	    
	    if (hasCoinc_w_C == true && passCRV == false && considerEvent == true)
	      { 
                total_nevents_all_no_mom_cut_veto_C->Fill(threshold);
              }

            if (hasCoinc_w_C3 == true && passCRV == false && considerEvent == true &&sector_number == 23)
              {
               	total_nevents_all_no_mom_cut_veto_C3->Fill(threshold);
              }
            else if ((hasCoinc_w_C3 == false && considerEvent == true && sector_number==23) || (sector_number == 23 && passCRV == true && considerEvent == true))
              {
		if (threshold==8)
		  std::cout << "C3 unveto event num: " <<	event_num << "\tsubrun: " << event_subrun << "\t num coincidence in event: " << total_coincidence_pass <<	std::endl;
               	total_nevents_all_no_mom_cut_unveto_C3->Fill(threshold);
		if (threshold==8)
		  {
		    if (total_coincidence_pass == 0)
                      std::cout	<< "total_pass = 0; event num = " << event_num << "\t event_subrun = " << event_subrun <<	std::endl;
		    num_coinc_in_unvetoed_sectors->Fill(total_coincidence_pass);
		  }
	      }
	    
	    if (considerEvent == true)
	      total_nevents_all_no_mom_cut->Fill(threshold);
	    
	    if (considerEvent == true && sector_number == 0)
              total_nevents_all_no_mom_cut_R1->Fill(threshold);
	    
	    if (considerEvent == true && sector_number == 1)
              total_nevents_all_no_mom_cut_R2->Fill(threshold);
	    if (considerEvent == true && sector_number == 2)
              total_nevents_all_no_mom_cut_R3->Fill(threshold);
	    if (considerEvent == true && sector_number == 3)
              total_nevents_all_no_mom_cut_R4->Fill(threshold);
	    if (considerEvent == true && sector_number == 4)
              total_nevents_all_no_mom_cut_R5->Fill(threshold);
	    if (considerEvent == true && sector_number == 5)
              total_nevents_all_no_mom_cut_R6->Fill(threshold);

	    if (considerEvent == true && (sector_number==0 || sector_number==1	|| sector_number==2 ||	sector_number==3 || sector_number==4 || sector_number==5))
              total_nevents_all_no_mom_cut_R->Fill(threshold);
	    
	    if (considerEvent == true && (sector_number==9 || sector_number==10 || sector_number==11 || sector_number==12 || sector_number==13))
	      total_nevents_all_no_mom_cut_T->Fill(threshold);
	    
	    if (considerEvent == true && sector_number==9)
              total_nevents_all_no_mom_cut_T1->Fill(threshold);

            if (considerEvent == true && sector_number==10)
              total_nevents_all_no_mom_cut_T2->Fill(threshold);
            if (considerEvent == true && sector_number==11)
              total_nevents_all_no_mom_cut_T3->Fill(threshold);
            if (considerEvent == true && sector_number==12)
              total_nevents_all_no_mom_cut_T4->Fill(threshold);
            if (considerEvent == true && sector_number==13)
              total_nevents_all_no_mom_cut_T5->Fill(threshold);

	    
	     if (considerEvent == true && sector_number == 6)
	       total_nevents_all_no_mom_cut_L1->Fill(threshold);

	     if (considerEvent == true && sector_number == 7)
	       total_nevents_all_no_mom_cut_L2->Fill(threshold);
	     if (considerEvent == true && sector_number == 8)
	       total_nevents_all_no_mom_cut_L3->Fill(threshold);

	     if (considerEvent == true && (sector_number==6 || sector_number==7 || sector_number==8))
              total_nevents_all_no_mom_cut_L->Fill(threshold);

	     
	     if (considerEvent == true && sector_number == 14)
	       total_nevents_all_no_mom_cut_E1->Fill(threshold);

             if (considerEvent == true && sector_number == 15)
               total_nevents_all_no_mom_cut_E2->Fill(threshold);

	     //U1
	     if (considerEvent == true && sector_number == 16)
               total_nevents_all_no_mom_cut_U1->Fill(threshold);

	     
	     //D1
	     if (considerEvent == true && sector_number == 17)
               total_nevents_all_no_mom_cut_D1->Fill(threshold);

	     ///C3
	     if (considerEvent == true && sector_number == 23)
               total_nevents_all_no_mom_cut_C3->Fill(threshold);

	     if (considerEvent == true && sector_number == -1)
	       total_nevents_all_no_mom_cut_invalid->Fill(threshold);

	     if (threshold == 8 && considerEvent== true && match == true)
               h_match->Fill(1);
             else if (threshold == 8 && considerEvent == true && match == false)
	       h_match->Fill(-1);



	     if (match == false && threshold == 8)
	       {

		 std::cout << "===== NO MATCH =====================" << std::endl;
		 std::cout << "sector number = " << sector_number << std::endl;
		 h_no_match->Fill(sector_number);
		 if (hasCoinc_w_R1)
		   std::cout << "has R1" << std::endl;
		 if (hasCoinc_w_R2)
                   std::cout <<	"has R2" << std::endl;
		 if (hasCoinc_w_R3)
                   std::cout <<	"has R3" << std::endl;
		 if (hasCoinc_w_R4)
                   std::cout <<	"has R4" << std::endl;
		 if (hasCoinc_w_R5)
                   std::cout <<	"has R5" << std::endl;
		 if (hasCoinc_w_R6)
                   std::cout <<	"has R6" << std::endl;
		 
		 if (hasCoinc_w_L1)
                   std::cout <<	"has L1" << std::endl;
		 if (hasCoinc_w_L2)
                   std::cout <<	"has L2" << std::endl;
		 if (hasCoinc_w_L3)
                   std::cout <<	"has L3" << std::endl;
		 
		 if (hasCoinc_w_T1)
                   std::cout <<	"has T1" << std::endl;
		 if (hasCoinc_w_T2)
                   std::cout <<	"has T2" << std::endl;
		 if (hasCoinc_w_T3)
                   std::cout <<	"has T3" << std::endl;
		 if (hasCoinc_w_T4)
		   std::cout <<	"has T4" << std::endl;
		 if (hasCoinc_w_T5)
		   std::cout <<	"has T5" << std::endl;
		 
		 if (hasCoinc_w_E1)
                   std::cout <<	"has E1" << std::endl;
		 if (hasCoinc_w_E2)
                   std::cout <<	"has E2" << std::endl;
		 
		 if (hasCoinc_w_U1)
                   std::cout <<	"has U1" << std::endl;
		 
		 if (hasCoinc_w_D1)
                   std::cout <<	"has D1" << std::endl;
		 if (hasCoinc_w_D2)
                   std::cout <<	"has D2" << std::endl;
		 if (hasCoinc_w_D3)
                   std::cout <<	"has D3" << std::endl;
		 if (hasCoinc_w_D4)
                   std::cout <<	"has D4" << std::endl;
		 
		 if (hasCoinc_w_C1)
                   std::cout <<	"has C1" << std::endl;
		 if (hasCoinc_w_C2)
                   std::cout <<	"has C2" << std::endl;
		 if (hasCoinc_w_C3)
                   std::cout <<	"has C3" << std::endl;
		 if (hasCoinc_w_C4)
                   std::cout <<	"has C4" << std::endl;

	       }
	     

	     
	    
	   

	  }
      }
  }


  // to print to a file
  // print t_window_low, t_window_high
  // veto efficiency for mix2bb at 8, 40, 50 PE and up and low errors
  // then from cosmics, unveto rate at 8, 40, 50 PE and up and low errors
  
  TEfficiency* pEff_veto_no_mom_cut = new TEfficiency(*total_nevents_all_no_mom_cut_veto,*total_nevents_all_no_mom_cut);
  
  TEfficiency* pEff_veto_no_mom_cut_R = new TEfficiency(*total_nevents_all_no_mom_cut_veto_R,*total_nevents_all_no_mom_cut);
  TEfficiency* pEff_veto_no_mom_cut_L = new TEfficiency(*total_nevents_all_no_mom_cut_veto_L,*total_nevents_all_no_mom_cut);
  TEfficiency* pEff_veto_no_mom_cut_T = new TEfficiency(*total_nevents_all_no_mom_cut_veto_T,*total_nevents_all_no_mom_cut);
  TEfficiency* pEff_veto_no_mom_cut_E = new TEfficiency(*total_nevents_all_no_mom_cut_veto_E,*total_nevents_all_no_mom_cut);
  TEfficiency* pEff_veto_no_mom_cut_U = new TEfficiency(*total_nevents_all_no_mom_cut_veto_U,*total_nevents_all_no_mom_cut);
  TEfficiency* pEff_veto_no_mom_cut_D = new TEfficiency(*total_nevents_all_no_mom_cut_veto_D,*total_nevents_all_no_mom_cut);
  TEfficiency* pEff_veto_no_mom_cut_C = new TEfficiency(*total_nevents_all_no_mom_cut_veto_C,*total_nevents_all_no_mom_cut);

  TEfficiency* pEff_unveto_no_mom_cut_R_total = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_R_total,*total_nevents_all_no_mom_cut_R);
  TEfficiency* pEff_unveto_no_mom_cut_L_total = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_L_total,*total_nevents_all_no_mom_cut_L);
  TEfficiency* pEff_unveto_no_mom_cut_T_total = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_T_total,*total_nevents_all_no_mom_cut_T);

  
  TEfficiency* pEff_veto_no_mom_cut_T1 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_T1,*total_nevents_all_no_mom_cut_T1);
  TEfficiency* pEff_veto_no_mom_cut_T2 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_T2,*total_nevents_all_no_mom_cut_T2);
  TEfficiency* pEff_veto_no_mom_cut_T3 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_T3,*total_nevents_all_no_mom_cut_T3);
  TEfficiency* pEff_veto_no_mom_cut_T4 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_T4,*total_nevents_all_no_mom_cut_T4);
  TEfficiency* pEff_veto_no_mom_cut_T5 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_T5,*total_nevents_all_no_mom_cut_T5);

  TEfficiency* pEff_veto_no_mom_cut_R1 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_R1,*total_nevents_all_no_mom_cut_R1);
  TEfficiency* pEff_veto_no_mom_cut_R2 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_R2,*total_nevents_all_no_mom_cut_R2);
  TEfficiency* pEff_veto_no_mom_cut_R3 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_R3,*total_nevents_all_no_mom_cut_R3);
  TEfficiency* pEff_veto_no_mom_cut_R4 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_R4,*total_nevents_all_no_mom_cut_R4);
  TEfficiency* pEff_veto_no_mom_cut_R5 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_R5,*total_nevents_all_no_mom_cut_R5);
  TEfficiency* pEff_veto_no_mom_cut_R6 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_R6,*total_nevents_all_no_mom_cut_R6);

  TEfficiency* pEff_veto_no_mom_cut_L1 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_L1,*total_nevents_all_no_mom_cut_L1);
  TEfficiency* pEff_veto_no_mom_cut_L2 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_L2,*total_nevents_all_no_mom_cut_L2);
  TEfficiency* pEff_veto_no_mom_cut_L3 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_L3,*total_nevents_all_no_mom_cut_L3);

  
  TEfficiency* pEff_veto_no_mom_cut_E1 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_E1,*total_nevents_all_no_mom_cut_E1);
  TEfficiency* pEff_veto_no_mom_cut_E2 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_E2,*total_nevents_all_no_mom_cut_E2);

  TEfficiency* pEff_veto_no_mom_cut_U1 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_U1,*total_nevents_all_no_mom_cut_U1);
  TEfficiency* pEff_veto_no_mom_cut_D1 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_D1,*total_nevents_all_no_mom_cut_D1);
  TEfficiency* pEff_veto_no_mom_cut_C3 = new TEfficiency(*total_nevents_all_no_mom_cut_veto_C3,*total_nevents_all_no_mom_cut_C3);
  
  TEfficiency* pEff_unveto_no_mom_cut_T1 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_T1,*total_nevents_all_no_mom_cut_T1);
  TEfficiency* pEff_unveto_no_mom_cut_T2 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_T2,*total_nevents_all_no_mom_cut_T2);
  TEfficiency* pEff_unveto_no_mom_cut_T3 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_T3,*total_nevents_all_no_mom_cut_T3);
  TEfficiency* pEff_unveto_no_mom_cut_T4 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_T4,*total_nevents_all_no_mom_cut_T4);
  TEfficiency* pEff_unveto_no_mom_cut_T5 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_T5,*total_nevents_all_no_mom_cut_T5);

  TEfficiency* pEff_unveto_no_mom_cut_R1 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_R1,*total_nevents_all_no_mom_cut_R1);
  TEfficiency* pEff_unveto_no_mom_cut_R2 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_R2,*total_nevents_all_no_mom_cut_R2);
  TEfficiency* pEff_unveto_no_mom_cut_R3 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_R3,*total_nevents_all_no_mom_cut_R3);
  TEfficiency* pEff_unveto_no_mom_cut_R4 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_R4,*total_nevents_all_no_mom_cut_R4);
  TEfficiency* pEff_unveto_no_mom_cut_R5 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_R5,*total_nevents_all_no_mom_cut_R5);
  TEfficiency* pEff_unveto_no_mom_cut_R6 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_R6,*total_nevents_all_no_mom_cut_R6);

  TEfficiency* pEff_unveto_no_mom_cut_L1 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_L1,*total_nevents_all_no_mom_cut_L1);
  TEfficiency* pEff_unveto_no_mom_cut_L2 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_L2,*total_nevents_all_no_mom_cut_L2);
  TEfficiency* pEff_unveto_no_mom_cut_L3 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_L3,*total_nevents_all_no_mom_cut_L3);


  TEfficiency* pEff_unveto_no_mom_cut_E1 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_E1,*total_nevents_all_no_mom_cut_E1);
  TEfficiency* pEff_unveto_no_mom_cut_E2 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_E2,*total_nevents_all_no_mom_cut_E2);

  TEfficiency* pEff_unveto_no_mom_cut_U1 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_U1,*total_nevents_all_no_mom_cut_U1);
  TEfficiency* pEff_unveto_no_mom_cut_D1 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_D1,*total_nevents_all_no_mom_cut_D1);
  TEfficiency* pEff_unveto_no_mom_cut_C3 = new TEfficiency(*total_nevents_all_no_mom_cut_unveto_C3,*total_nevents_all_no_mom_cut_C3);
  
  std::string filename_out = "deadtime_unvetoed_rate_vary_twindow.txt";
  std::fstream file(filename_out,ios::app);
  

  TEfficiency* pEff_unveto_no_mom_cut = new TEfficiency(*total_nevents_all_no_mom_cut_unveto,*total_nevents_all_no_mom_cut);

  pEff_veto_no_mom_cut->SetName("pEff_veto_no_mom_cut");
  pEff_unveto_no_mom_cut->SetName("pEff_unveto_no_mom_cut");

  pEff_veto_no_mom_cut_R->SetName("pEff_veto_no_mom_cut_R");
  pEff_veto_no_mom_cut_L->SetName("pEff_veto_no_mom_cut_L");
  pEff_veto_no_mom_cut_T->SetName("pEff_veto_no_mom_cut_T");
  pEff_veto_no_mom_cut_E->SetName("pEff_veto_no_mom_cut_E");
  pEff_veto_no_mom_cut_U->SetName("pEff_veto_no_mom_cut_U");
  pEff_veto_no_mom_cut_D->SetName("pEff_veto_no_mom_cut_D");
  pEff_veto_no_mom_cut_C->SetName("pEff_veto_no_mom_cut_C");

  pEff_veto_no_mom_cut_T1->SetName("pEff_veto_no_mom_cut_T1");
  pEff_veto_no_mom_cut_T2->SetName("pEff_veto_no_mom_cut_T2");
  pEff_veto_no_mom_cut_T3->SetName("pEff_veto_no_mom_cut_T3");
  pEff_veto_no_mom_cut_T4->SetName("pEff_veto_no_mom_cut_T4");
  pEff_veto_no_mom_cut_T5->SetName("pEff_veto_no_mom_cut_T5");

  pEff_unveto_no_mom_cut_T1->SetName("pEff_unveto_no_mom_cut_T1");
  pEff_unveto_no_mom_cut_T2->SetName("pEff_unveto_no_mom_cut_T2");
  pEff_unveto_no_mom_cut_T3->SetName("pEff_unveto_no_mom_cut_T3");
  pEff_unveto_no_mom_cut_T4->SetName("pEff_unveto_no_mom_cut_T4");
  pEff_unveto_no_mom_cut_T5->SetName("pEff_unveto_no_mom_cut_T5");
  
  pEff_veto_no_mom_cut_R1->SetName("pEff_veto_no_mom_cut_R1");
  pEff_veto_no_mom_cut_R2->SetName("pEff_veto_no_mom_cut_R2");
  pEff_veto_no_mom_cut_R3->SetName("pEff_veto_no_mom_cut_R3");
  pEff_veto_no_mom_cut_R4->SetName("pEff_veto_no_mom_cut_R4");
  pEff_veto_no_mom_cut_R5->SetName("pEff_veto_no_mom_cut_R5");
  pEff_veto_no_mom_cut_R6->SetName("pEff_veto_no_mom_cut_R6");

  pEff_unveto_no_mom_cut_R1->SetName("pEff_unveto_no_mom_cut_R1");
  pEff_unveto_no_mom_cut_R2->SetName("pEff_unveto_no_mom_cut_R2");
  pEff_unveto_no_mom_cut_R3->SetName("pEff_unveto_no_mom_cut_R3");
  pEff_unveto_no_mom_cut_R4->SetName("pEff_unveto_no_mom_cut_R4");
  pEff_unveto_no_mom_cut_R5->SetName("pEff_unveto_no_mom_cut_R5");
  pEff_unveto_no_mom_cut_R6->SetName("pEff_unveto_no_mom_cut_R6");
  
  pEff_veto_no_mom_cut_E1->SetName("pEff_veto_no_mom_cut_E1");
  pEff_veto_no_mom_cut_E2->SetName("pEff_veto_no_mom_cut_E2");

  pEff_veto_no_mom_cut_U1->SetName("pEff_veto_no_mom_cut_U1");
  pEff_veto_no_mom_cut_D1->SetName("pEff_veto_no_mom_cut_D1");
  pEff_veto_no_mom_cut_C3->SetName("pEff_veto_no_mom_cut_C3");

  
  pEff_unveto_no_mom_cut_E1->SetName("pEff_unveto_no_mom_cut_E1");
  pEff_unveto_no_mom_cut_E2->SetName("pEff_unveto_no_mom_cut_E2");

  pEff_unveto_no_mom_cut_U1->SetName("pEff_unveto_no_mom_cut_U1");
  pEff_unveto_no_mom_cut_D1->SetName("pEff_unveto_no_mom_cut_D1");
  pEff_unveto_no_mom_cut_C3->SetName("pEff_unveto_no_mom_cut_C3");
  
  pEff_veto_no_mom_cut_L1->SetName("pEff_veto_no_mom_cut_L1");
  pEff_veto_no_mom_cut_L2->SetName("pEff_veto_no_mom_cut_L2");
  pEff_veto_no_mom_cut_L3->SetName("pEff_veto_no_mom_cut_L3");

  pEff_unveto_no_mom_cut_L1->SetName("pEff_unveto_no_mom_cut_L1");
  pEff_unveto_no_mom_cut_L2->SetName("pEff_unveto_no_mom_cut_L2");
  pEff_unveto_no_mom_cut_L3->SetName("pEff_unveto_no_mom_cut_L3");

  pEff_unveto_no_mom_cut_R_total->SetName("pEff_unveto_no_mom_cut_R_total");
  pEff_unveto_no_mom_cut_T_total->SetName("pEff_unveto_no_mom_cut_T_total");
  pEff_unveto_no_mom_cut_L_total->SetName("pEff_unveto_no_mom_cut_L_total");
  
  TFile *fout = new TFile(fileout_name.c_str(),"RECREATE");

  num_coinc_in_unvetoed_sectors->Write();
  h_match->Write();
  h_no_match->Write();
  pEff_unveto_no_mom_cut_R_total->Write();
  pEff_unveto_no_mom_cut_T_total->Write();
  pEff_unveto_no_mom_cut_L_total->Write();

  total_nevents_all_no_mom_cut_unveto_R_total->Write();
  total_nevents_all_no_mom_cut_R->Write();

  total_nevents_all_no_mom_cut_unveto_L_total->Write();
  total_nevents_all_no_mom_cut_L->Write();

  total_nevents_all_no_mom_cut_unveto_T_total->Write();
  total_nevents_all_no_mom_cut_T->Write();
  
  h_sector_number->Write();
  total_nevents_summed_veto->Write();
  pEff_veto_no_mom_cut->Write();
  pEff_unveto_no_mom_cut->Write();


  pEff_veto_no_mom_cut_R->Write();
  pEff_veto_no_mom_cut_L->Write();
  pEff_veto_no_mom_cut_T->Write();
  pEff_veto_no_mom_cut_E->Write();
  pEff_veto_no_mom_cut_U->Write();
  pEff_veto_no_mom_cut_D->Write();
  pEff_veto_no_mom_cut_C->Write();


  pEff_veto_no_mom_cut_T1->Write();
  pEff_veto_no_mom_cut_T2->Write();
  pEff_veto_no_mom_cut_T3->Write();
  pEff_veto_no_mom_cut_T4->Write();
  pEff_veto_no_mom_cut_T5->Write();

  pEff_unveto_no_mom_cut_T1->Write();
  pEff_unveto_no_mom_cut_T2->Write();
  pEff_unveto_no_mom_cut_T3->Write();
  pEff_unveto_no_mom_cut_T4->Write();
  pEff_unveto_no_mom_cut_T5->Write();

  
  pEff_veto_no_mom_cut_R1->Write();
  pEff_veto_no_mom_cut_R2->Write();
  pEff_veto_no_mom_cut_R3->Write();
  pEff_veto_no_mom_cut_R4->Write();
  pEff_veto_no_mom_cut_R5->Write();
  pEff_veto_no_mom_cut_R6->Write();


  pEff_unveto_no_mom_cut_R1->Write();
  pEff_unveto_no_mom_cut_R2->Write();
  pEff_unveto_no_mom_cut_R3->Write();
  pEff_unveto_no_mom_cut_R4->Write();
  pEff_unveto_no_mom_cut_R5->Write();
  pEff_unveto_no_mom_cut_R6->Write();
  
  pEff_veto_no_mom_cut_L1->Write();
  pEff_veto_no_mom_cut_L2->Write();
  pEff_veto_no_mom_cut_L3->Write();

  pEff_unveto_no_mom_cut_L1->Write();
  pEff_unveto_no_mom_cut_L2->Write();
  pEff_unveto_no_mom_cut_L3->Write();
  
  pEff_veto_no_mom_cut_E1->Write();
  pEff_veto_no_mom_cut_E2->Write();
  pEff_veto_no_mom_cut_U1->Write();
  pEff_veto_no_mom_cut_D1->Write();
  pEff_veto_no_mom_cut_C3->Write();

  
  pEff_unveto_no_mom_cut_E1->Write();
  pEff_unveto_no_mom_cut_E2->Write();
  pEff_unveto_no_mom_cut_U1->Write();
  pEff_unveto_no_mom_cut_D1->Write();
  pEff_unveto_no_mom_cut_C3->Write();
  
  total_nevents_all_no_mom_cut->Write();
  total_nevents_all_no_mom_cut_veto->Write();

  total_nevents_all_no_mom_cut_veto_R->Write();
  total_nevents_all_no_mom_cut_veto_L->Write();
  total_nevents_all_no_mom_cut_veto_T->Write();
  total_nevents_all_no_mom_cut_veto_E->Write();
  total_nevents_all_no_mom_cut_veto_U->Write();
  total_nevents_all_no_mom_cut_veto_D->Write();
  total_nevents_all_no_mom_cut_veto_C->Write();
  
  total_nevents_all_no_mom_cut_veto_T1->Write();
  total_nevents_all_no_mom_cut_veto_T2->Write();
  total_nevents_all_no_mom_cut_veto_T3->Write();
  total_nevents_all_no_mom_cut_veto_T4->Write();
  total_nevents_all_no_mom_cut_veto_T5->Write();

  total_nevents_all_no_mom_cut_unveto_T1->Write();
  total_nevents_all_no_mom_cut_unveto_T2->Write();
  total_nevents_all_no_mom_cut_unveto_T3->Write();
  total_nevents_all_no_mom_cut_unveto_T4->Write();
  total_nevents_all_no_mom_cut_unveto_T5->Write();
  
  total_nevents_all_no_mom_cut_veto_R1->Write();
  total_nevents_all_no_mom_cut_veto_R2->Write();
  total_nevents_all_no_mom_cut_veto_R3->Write();
  total_nevents_all_no_mom_cut_veto_R4->Write();
  total_nevents_all_no_mom_cut_veto_R5->Write();
  total_nevents_all_no_mom_cut_veto_R6->Write();

  total_nevents_all_no_mom_cut_unveto_R1->Write();
  total_nevents_all_no_mom_cut_unveto_R2->Write();
  total_nevents_all_no_mom_cut_unveto_R3->Write();
  total_nevents_all_no_mom_cut_unveto_R4->Write();
  total_nevents_all_no_mom_cut_unveto_R5->Write();
  total_nevents_all_no_mom_cut_unveto_R6->Write();

  
  total_nevents_all_no_mom_cut_veto_L1->Write();
  total_nevents_all_no_mom_cut_veto_L2->Write();
  total_nevents_all_no_mom_cut_veto_L3->Write();
  
  total_nevents_all_no_mom_cut_veto_E1->Write();
  total_nevents_all_no_mom_cut_veto_E2->Write();

  total_nevents_all_no_mom_cut_veto_U1->Write();
  total_nevents_all_no_mom_cut_veto_D1->Write();
  total_nevents_all_no_mom_cut_veto_C3->Write();

  
  total_nevents_all_no_mom_cut_unveto_L1->Write();
  total_nevents_all_no_mom_cut_unveto_L2->Write();
  total_nevents_all_no_mom_cut_unveto_L3->Write();

  total_nevents_all_no_mom_cut_unveto_E1->Write();
  total_nevents_all_no_mom_cut_unveto_E2->Write();
  
  total_nevents_all_no_mom_cut_unveto_U1->Write();
  total_nevents_all_no_mom_cut_unveto_D1->Write();
  total_nevents_all_no_mom_cut_unveto_C3->Write();

  
  total_nevents_all_no_mom_cut_unveto->Write();


  total_nevents_all_no_mom_cut_T1->Write();
  total_nevents_all_no_mom_cut_T2->Write();
  total_nevents_all_no_mom_cut_T3->Write();
  total_nevents_all_no_mom_cut_T4->Write();
  total_nevents_all_no_mom_cut_T5->Write();

  total_nevents_all_no_mom_cut_E1->Write();
  total_nevents_all_no_mom_cut_E2->Write();

  total_nevents_all_no_mom_cut_U1->Write();
  total_nevents_all_no_mom_cut_D1->Write();
  total_nevents_all_no_mom_cut_C3->Write();
 

  
  total_nevents_all_no_mom_cut_R1->Write();
  total_nevents_all_no_mom_cut_R2->Write();
  total_nevents_all_no_mom_cut_R3->Write();
  total_nevents_all_no_mom_cut_R4->Write();
  total_nevents_all_no_mom_cut_R5->Write();
  total_nevents_all_no_mom_cut_R6->Write();

  total_nevents_all_no_mom_cut_L1->Write();
  total_nevents_all_no_mom_cut_L2->Write();
  total_nevents_all_no_mom_cut_L3->Write();

  total_nevents_all_no_mom_cut_invalid->Write();
  total_nevents_all_no_mom_cut_unveto_invalid->Write();

  
  /*
  if (argc >= 2)
    {
      // printing number of arguments                                                                                                                      
      cout << "Number Of Arguments Passed: " << argc - 1
           << endl;
      cout << "================ Following Are The Command Line "
        "Arguments Passed ================"
           << endl;

      // printing all the arguments
      
      for (int i = 0; i < argc; ++i) {
	if (i == 0)
	  std::cout << "argv[" << i+1 << "]: " << "input filename: " <<  argv[i+1] << std::endl;
	else if (i == 1)
	  std::cout << "argv[" << i+1 << "]: " << "output filename: " <<  argv[i+1] << std::endl;
	else if ((i == 7 || i == 8 || i == 9 || i == 10) && isLLHR == true)
	  {
	    if (i == 7)
	      std::cout << "argv[" << i+1 << "]: " << "do a T sector LLHR? 1 = yes, any other integer = no: " << std::stoi(argv[i+1]) << std::endl;
	    else if (i == 8)
	      std::cout << "argv[" << i+1 << "]: " << "crv variable distribution file to use to train LLHR" << argv[i+1] << std::endl;
	    else if (i == 9)
	      {
	    std::cout << "argv[" << i+1 << "]: " << "Choice of 6 LLHR functions to use for T sector using a combination of 5 vars" << std::endl;
	    std::cout << "vars include: PEs/cluster, hits/cluster, sloper of cluster, delta T of cluster, PEs/hit. Choices are the following" << std::endl;
	    std::cout << "1. 3 vars (5 vars w/out deltaT or PEs/hit), 2. 3 vars (5 vars w/out slope and PEs/hit), 3. 4 vars (5 vars w/out PEs/hit)" << std::endl;
	    std::cout << "4. 3 vars (5 vars w/out slope and deltaT), 5. 4 vars (5 vars w/out delta T), 6. all 5 vars." << std::endl;
	    std::cout << "The choice for T-sector LLHR algorithm was: \t" << argv[i+1] << std::endl;
	      }
	    else if (i == 10)
	      {
		std::cout << "argv[" << i+1 << "]: " << "LLHR operating point to cut with: " << std::stof(argv[i+1]) << std::endl;
	      }
	  }
	else if (i == 2)
	  std::cout << "argv[" << i+1 << "]: " << "start time to consider events (cut out all events containing coincidences with start times before t_i in ns): " <<  std::stof(argv[i+1]) << std::endl;
	else if (i == 3)
	  std::cout << "argv[" << i+1 << "]: " << "end time to consider events (cut out all events containing coincidences with end times after t_f in ns): " <<  std::stof(argv[i+1]) << std::endl;
	else if (i == 4)
	  std::cout << "argv[" << i+1 << "]: " << "time window around coincidence window (start time to end time) to exclude a coincidence t_window in ns): " << std::stof(argv[i+1]) << std::endl;
	else if (i == 5)
	  std::cout << "argv[" << i+1 << "]: " << "min momentum of tracks considered for analysis: " << std::stof(argv[i+1]) << std::endl;
	else if (i == 6)
	  std::cout << "argv[" << i+1 << "]: " << "max momentum of tracks considered for analysis: " << std::stof(argv[i+1]) << std::endl;
      }
      
      
    }
  */
  float total = total_nevents_all_no_mom_cut->GetBinContent(100);




  std::cout << "========================= Some performance stats  =======================" << std::endl;
  std::cout << "total number of events (vetoed + unvetoed): " << total_nevents_all_no_mom_cut->GetBinContent(100) << std::endl;
  std::cout << "total veto efficiency at 8 PEs: " << pEff_veto_no_mom_cut->GetEfficiency(9) << std::endl;
  std::cout << "error = + " << pEff_veto_no_mom_cut->GetEfficiencyErrorUp(9) << " / - " << pEff_veto_no_mom_cut->GetEfficiencyErrorLow(9) << std::endl;
  std::cout << "should have been vetoed: " << total_nevents_all_below_thresh->GetBinContent(9)/total_nevents_all_no_mom_cut->GetBinContent(9) << std::endl;
  std::cout << "total veto efficiency at 40 PEs: " << pEff_veto_no_mom_cut->GetEfficiency(41) << std::endl;
  std::cout << "error = + " << pEff_veto_no_mom_cut->GetEfficiencyErrorUp(41) << " / - " << pEff_veto_no_mom_cut->GetEfficiencyErrorLow(41) << std::endl;
  std::cout << "total veto efficiency at 50 PEs: " << pEff_veto_no_mom_cut->GetEfficiency(51) << std::endl;
   std::cout << "error = + " << pEff_veto_no_mom_cut->GetEfficiencyErrorUp(51) << " / - " << pEff_veto_no_mom_cut->GetEfficiencyErrorLow(51) << std::endl;
  std::cout << "total veto efficiency at 100 PEs: " << pEff_veto_no_mom_cut->GetEfficiency(100) << std::endl;
  std::cout << "total unvetoed count at 8 PEs: " << total_nevents_all_no_mom_cut_unveto->GetBinContent(9) << std::endl;
  std::cout << "(unveto)/total = " << (total_nevents_all_no_mom_cut_unveto->GetBinContent(9)) / total << std::endl;
  std::cout << "total unvetoed count at 40 PEs: " << total_nevents_all_no_mom_cut_unveto->GetBinContent(41) << std::endl;
  std::cout << "(unveto)/total = " << (total_nevents_all_no_mom_cut_unveto->GetBinContent(41)) / total << std::endl;
  std::cout << "total unvetoed count at 50 PEs: " << total_nevents_all_no_mom_cut_unveto->GetBinContent(51) << std::endl;
  std::cout << "(unveto)/total = " << (total_nevents_all_no_mom_cut_unveto->GetBinContent(51)) / total << std::endl;
  std::cout << "total unvetoed count at 100 PEs: " << total_nevents_all_no_mom_cut_unveto->GetBinContent(101) << std::endl;
  std::cout << "(unveto)/total = " << (total_nevents_all_no_mom_cut_unveto->GetBinContent(101)) / total << std::endl;

  /*
    if (argc >= 2)
    {
      // printing number of arguments                                                                                                                     \

      print << "Number Of Arguments Passed: " << argc - 1
           << endl;
      print << "================ Following Are The Command Line "
        "Arguments Passed ================"
           << endl;

      // printing all the arguments     

      for (int i = 0; i < argc; ++i) {
        if (i == 0)
          print << "argv[" << i+1 << "]: " << "input filename: " <<  argv[i+1] << std::endl;
        else if (i == 1)
          print << "argv[" << i+1 << "]: " << "output filename: " <<  argv[i+1] << std::endl;
        else if (i == 2)
          {
            print << "argv[" << i+1 << "]: " << "Choice of 6 LLHR functions to use for T sector using a combination of 5 vars" << std::endl;
            print << "vars include: PEs/cluster, hits/cluster, sloper of cluster, delta T of cluster, PEs/hit. Choices are the following" << std::endl;
 print << "1. 3 vars (5 vars w/out deltaT or PEs/hit), 2. 3 vars (5 vars w/out slope and PEs/hit), 3. 4 vars (5 vars w/out PEs/hit)" << std::endl;
            print << "4. 3 vars (5 vars w/out slope and deltaT), 5. 4 vars (5 vars w/out delta T), 6. all 5 vars." << std::endl;
            print << "The choice for T-sector LLHR algorithm was: \t" << argv[i+1] << std::endl;
          }
        else if (i == 3)
          print << "argv[" << i+1 << "]: " << "The T-sector LLHR cutoff value is: " <<  argv[i+1] << std::endl;
	else if (i == 4)
          {
            print << "argv[" << i+1 << "]: " << "Choice of 6 LLHR functions to use for Ext sector using a combination of 5 vars" << std::endl;
            print << "vars include: PEs/cluster, hits/cluster, sloper of cluster, delta T of cluster, PEs/hit. Choices are the following" << std::endl;
            print << "1. 3 vars (5 vars w/out deltaT or PEs/hit), 2. 3 vars (5 vars w/out slope and PEs/hit), 3. 4 vars (5 vars w/out PEs/hit)" << std::endl;
            print << "4. 3 vars (5 vars w/out slope and deltaT), 5. 4 vars (5 vars w/out delta T), 6. all 5 vars." <<       std::endl;
            print << "The choice for Ext-sector LLHR algorithm was: \t"     << argv[i+1] << std::endl;
          }
	else if (i == 5)
          print << "argv[" << i+1 << "]: " << "The Ext-sector LLHR cutoff value is: " <<  argv[i+1] << std::endl;
        else if (i == 6)
          print << "argv[" << i+1 << "]: " << "start time to consider events (cut out all events containing coincidences with start times before t_i in ns): " <<  std::stof(argv[i+1]) << std::endl;
        else if (i == 7)
          print << "argv[" << i+1 << "]: " << "start time to consider events (cut out all events containing coincidences with end times after t_f in ns): " <<  std::stof(argv[i+1]) << std::endl;
	else if (i == 8)
          print << "argv[" << i+1 << "]: " << "time window around coincidence window (start time to end time) to exclude a coincidence t_window in ns): " << std::stof(argv[i+1]) << std::endl;
        else if (i == 9)
          print << "argv[" << i+1 << "]: " << "min momentum of tracks considered for analysis: " << std::stof(argv[i+1]) << std::endl;
        else if (i == 10)
          print << "argv[" << i+1 << "]: " << "max momentum of tracks considered for analysis: " << std::stof(argv[i+1]) << std::endl;
      }


    }
  */
    print << "========================= Some performance stats =======================" << std::endl;
    print << "total number of events (vetoed + unvetoed): " << total_nevents_all_no_mom_cut->GetBinContent(100) << std::endl;
    print << "total veto efficiency at 8 PEs: " << pEff_veto_no_mom_cut->GetEfficiency(9) << std::endl;
    print << "error = + " << pEff_veto_no_mom_cut->GetEfficiencyErrorUp(9) << " / - " << pEff_veto_no_mom_cut->GetEfficiencyErrorLow(9) << std::endl;
    print << "total veto efficiency at 40 PEs: " << pEff_veto_no_mom_cut->GetEfficiency(41) << std::endl;
    print << "error = + " << pEff_veto_no_mom_cut->GetEfficiencyErrorUp(41) << " / - " << pEff_veto_no_mom_cut->GetEfficiencyErrorLow(41) << std::endl;
    print << "total veto efficiency at 50 PEs: " << pEff_veto_no_mom_cut->GetEfficiency(51) << std::endl;
    print << "error = + " << pEff_veto_no_mom_cut->GetEfficiencyErrorUp(51) << " / - " << pEff_veto_no_mom_cut->GetEfficiencyErrorLow(51) << std::endl;
    print << "total veto efficiency at 100 PEs: " << pEff_veto_no_mom_cut->GetEfficiency(100) << std::endl;
    print << "total unvetoed count at 8 PEs: " << total_nevents_all_no_mom_cut_unveto->GetBinContent(9) << std::endl;
    print << "(total - unveto)/total = " << (total - total_nevents_all_no_mom_cut_unveto->GetBinContent(9)) / total << std::endl;
    print << "total unvetoed count at 40 PEs: " << total_nevents_all_no_mom_cut_unveto->GetBinContent(41) << std::endl;
    print << "(total - unveto)/total = " << (total - total_nevents_all_no_mom_cut_unveto->GetBinContent(41)) / total << std::endl;
    print << "total unvetoed count at 50 PEs: " << total_nevents_all_no_mom_cut_unveto->GetBinContent(51) << std::endl;
    print << "(total - unveto)/total = " << (total - total_nevents_all_no_mom_cut_unveto->GetBinContent(51)) / total << std::endl;
    print << "total unvetoed count at 100 PEs: " << total_nevents_all_no_mom_cut_unveto->GetBinContent(101) << std::endl;
    print << "(total - unveto)/total = " << (total - total_nevents_all_no_mom_cut_unveto->GetBinContent(101)) / total << std::endl;

    print.close();


    fout->Close();
}
