//./crvVarDists ../output_dir/electron_none_CosmicCRYSignalAllOnSpillTriggered_MDC2020-001.root ../output_dir/electron_none_CeEndpointMix2BBTriggered_MDC2020-001.root crvVarDists_MDC2020-001_hierarchy.root

#include "TFile.h"
#include "Defines.hh"
#include "TH1F.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TTreeReaderArray.h"
#include <iostream>
#include "ROOT/RVec.hxx"
#include "mu2e_namespace.hh"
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

  float t_i_start = 450;
  float t_f_start = 1550;
  float t_i_end = 450;
  float t_f_end = 1690;
  
  std::string filein_cosmic(argv[1]);
  std::string fileout(argv[3]);
  
  TFile *fin_cosmic = TFile::Open(filein_cosmic.c_str());

  std::string filein_mix2bb(argv[2]);

  TFile *fin_mix2bb = TFile::Open(filein_mix2bb.c_str());

  
  // read in the outTree here

  TTreeReader myReader_cosmic("outTree",fin_cosmic);
  
  TTreeReaderValue<float> my_trkfit_mom_R_cosmic(myReader_cosmic,"trkfit_mom_R");
  TTreeReaderValue<float> my_trkfit_time_cosmic(myReader_cosmic,"trkfit_time");
  TTreeReaderValue<int> my_pdg_parent_cosmic(myReader_cosmic,"pdg_parent");
  TTreeReaderValue<int> my_pdg_child_cosmic(myReader_cosmic,"pdg_child");
  TTreeReaderValue<int> my_event_num_cosmic(myReader_cosmic,"event_num");
  TTreeReaderValue<int> my_event_subrun_cosmic(myReader_cosmic,"event_subrun");
  TTreeReaderValue<std::vector<mu2e::CrvHitInfoReco>> my_crvcoincs_cosmic(myReader_cosmic,"crvcoincs_reco");
  //  TTreeReaderValue<float> my_pdg_parent_mom_cosmic(myReader_cosmic,"pdg_parent_mom");
  TTreeReaderValue<std::vector<mu2e::CrvHitInfoMC>> my_crvcoincsmc_cosmic(myReader_cosmic,"crvcoincs_mc");

  
  
  TH1F *crv_coinc_angle_T_cosmic = new TH1F("crv_coinc_angle_T_cosmic","crv_coinc_angle_T_cosmic",400,-10,10);
  TH1F *crv_coinc_PEs_T_cosmic = new TH1F("crv_coinc_PEs_T_cosmic","crv_coinc_PEs_T_cosmic",400,0,4000);
  TH1F *crv_coinc_nHits_T_cosmic = new TH1F("crv_coinc_nHits_T_cosmic","crv_coinc_nHits_T_cosmic",70,0,70);
  TH1F *crv_coinc_deltaT_T_cosmic = new TH1F("crv_coinc_deltaT_T_cosmic","crv_coinc_deltaT_cosmic",200,-1600,1800);
  TH1F *crv_PEs_per_hit_T_cosmic = new TH1F("crv_PEs_per_hit_T_cosmic","crv_PEs_per_hit_T_cosmic",100,0,160);
  
  TH1F *crv_coinc_angle_T_mix2bb = new TH1F("crv_coinc_angle_T_mix2bb","crv_coinc_angle_T_mix2bb",400,-10,10);
  TH1F *crv_coinc_PEs_T_mix2bb = new TH1F("crv_coinc_PEs_T_mix2bb","crv_coinc_PEs_T_mix2bb",400,0,4000);
  TH1F *crv_coinc_nHits_T_mix2bb = new TH1F("crv_coinc_nHits_T_mix2bb","crv_coinc_nHits_T_mix2bb",70,0,70);
  TH1F *crv_coinc_deltaT_T_mix2bb = new TH1F("crv_coinc_deltaT_T_mix2bb","crv_coinc_deltaT_mix2bb",200,-1600,1800);
  TH1F *crv_PEs_per_hit_T_mix2bb = new TH1F("crv_PEs_per_hit_T_mix2bb","crv_PEs_per_hit_T_mix2bb",100,0,160);

  TH1F *crv_coinc_angle_Ext_cosmic = new TH1F("crv_coinc_angle_Ext_cosmic","crv_coinc_angle_Ext_cosmic",400,-10,10);
  TH1F *crv_coinc_PEs_Ext_cosmic = new TH1F("crv_coinc_PEs_Ext_cosmic","crv_coinc_PEs_Ext_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_Ext_cosmic_wide = new TH1F("crv_coinc_PEs_Ext_cosmic_wide","crv_coinc_PEs_Ext_cosmic_wide",1700,0,17000);
  TH1F *crv_coinc_nHits_Ext_cosmic = new TH1F("crv_coinc_nHits_Ext_cosmic","crv_coinc_nHits_Ext_cosmic",70,0,70);
  TH1F *crv_coinc_deltaT_Ext_cosmic = new TH1F("crv_coinc_deltaT_Ext_cosmic","crv_coinc_deltaT_Ext_cosmic",200,-1600,1800);
  TH1F *crv_PEs_per_hit_Ext_cosmic = new TH1F("crv_PEs_per_hit_Ext_cosmic","crv_PEs_per_hit_Ext_cosmic",100,0,160);
  
  TH1F *crv_coinc_angle_Ext_mix2bb = new TH1F("crv_coinc_angle_Ext_mix2bb","crv_coinc_angle_Ext_mix2bb",400,-10,10);
  TH1F *crv_coinc_PEs_Ext_mix2bb = new TH1F("crv_coinc_PEs_Ext_mix2bb","crv_coinc_PEs_Ext_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_Ext_mix2bb_wide = new TH1F("crv_coinc_PEs_Ext_mix2bb_wide","crv_coinc_PEs_Ext_mix2bb_wide",400,0,4000);
  TH1F *crv_coinc_nHits_Ext_mix2bb = new TH1F("crv_coinc_nHits_Ext_mix2bb","crv_coinc_nHits_Ext_mix2bb",200,0,200);
  TH1F *crv_coinc_deltaT_Ext_mix2bb = new TH1F("crv_coinc_deltaT_Ext_mix2bb","crv_coinc_deltaT_Ext_mix2bb",200,-1600,1800);
  TH1F *crv_PEs_per_hit_Ext_mix2bb = new TH1F("crv_PEs_per_hit_Ext_mix2bb","crv_PEs_per_hit_Ext_mix2bb",100,0,300);


  TH1F *crv_coinc_angle_R_cosmic = new TH1F("crv_coinc_angle_R_cosmic","crv_coinc_angle_R_cosmic",400,-10,10);
  TH1F *crv_coinc_PEs_R_cosmic = new TH1F("crv_coinc_PEs_R_cosmic","crv_coinc_PEs_R_cosmic",400,0,4000);
  TH1F *crv_coinc_nHits_R_cosmic = new TH1F("crv_coinc_nHits_R_cosmic","crv_coinc_nHits_R_cosmic",70,0,70);
  TH1F *crv_coinc_deltaT_R_cosmic = new TH1F("crv_coinc_deltaT_R_cosmic","crv_coinc_deltaT_R_cosmic",200,-1600,1800);
  TH1F *crv_PEs_per_hit_R_cosmic = new TH1F("crv_PEs_per_hit_R_cosmic","crv_PEs_per_hit_R_cosmic",100,0,160);

  TH1F *crv_coinc_angle_R_mix2bb = new TH1F("crv_coinc_angle_R_mix2bb","crv_coinc_angle_R_mix2bb",400,-10,10);
  TH1F *crv_coinc_PEs_R_mix2bb = new TH1F("crv_coinc_PEs_R_mix2bb","crv_coinc_PEs_R_mix2bb",400,0,4000);
  TH1F *crv_coinc_nHits_R_mix2bb = new TH1F("crv_coinc_nHits_R_mix2bb","crv_coinc_nHits_R_mix2bb",70,0,70);
  TH1F *crv_coinc_deltaT_R_mix2bb = new TH1F("crv_coinc_deltaT_R_mix2bb","crv_coinc_deltaT_R_mix2bb",200,-1600,1800);
  TH1F *crv_PEs_per_hit_R_mix2bb = new TH1F("crv_PEs_per_hit_R_mix2bb","crv_PEs_per_hit_R_mix2bb",100,0,160);

    TH1F *crv_coinc_angle_L_cosmic = new TH1F("crv_coinc_angle_L_cosmic","crv_coinc_angle_L_cosmic",400,-10,10);
  TH1F *crv_coinc_PEs_L_cosmic = new TH1F("crv_coinc_PEs_L_cosmic","crv_coinc_PEs_L_cosmic",400,0,4000);
  TH1F *crv_coinc_nHits_L_cosmic = new TH1F("crv_coinc_nHits_L_cosmic","crv_coinc_nHits_L_cosmic",70,0,70);
  TH1F *crv_coinc_deltaT_L_cosmic = new TH1F("crv_coinc_deltaT_L_cosmic","crv_coinc_deltaT_L_cosmic",200,-1600,1800);
  TH1F *crv_PEs_per_hit_L_cosmic = new TH1F("crv_PEs_per_hit_L_cosmic","crv_PEs_per_hit_L_cosmic",100,0,160);

    TH1F *crv_coinc_angle_L_mix2bb = new TH1F("crv_coinc_angle_L_mix2bb","crv_coinc_angle_L_mix2bb",400,-10,10);
  TH1F *crv_coinc_PEs_L_mix2bb = new TH1F("crv_coinc_PEs_L_mix2bb","crv_coinc_PEs_L_mix2bb",400,0,4000);
  TH1F *crv_coinc_nHits_L_mix2bb = new TH1F("crv_coinc_nHits_L_mix2bb","crv_coinc_nHits_L_mix2bb",70,0,70);
  TH1F *crv_coinc_deltaT_L_mix2bb = new TH1F("crv_coinc_deltaT_L_mix2bb","crv_coinc_deltaT_L_mix2bb",200,-1600,1800);
  TH1F *crv_PEs_per_hit_L_mix2bb = new TH1F("crv_PEs_per_hit_L_mix2bb","crv_PEs_per_hit_L_mix2bb",100,0,160);

    TH1F *crv_coinc_angle_U_cosmic = new TH1F("crv_coinc_angle_U_cosmic","crv_coinc_angle_U_cosmic",400,-10,10);
  TH1F *crv_coinc_PEs_U_cosmic = new TH1F("crv_coinc_PEs_U_cosmic","crv_coinc_PEs_U_cosmic",400,0,4000);
  TH1F *crv_coinc_nHits_U_cosmic = new TH1F("crv_coinc_nHits_U_cosmic","crv_coinc_nHits_U_cosmic",70,0,70);
  TH1F *crv_coinc_deltaT_U_cosmic = new TH1F("crv_coinc_deltaT_U_cosmic","crv_coinc_deltaT_U_cosmic",200,-1600,1800);
  TH1F *crv_PEs_per_hit_U_cosmic = new TH1F("crv_PEs_per_hit_U_cosmic","crv_PEs_per_hit_U_cosmic",100,0,160);

    TH1F *crv_coinc_angle_U_mix2bb = new TH1F("crv_coinc_angle_U_mix2bb","crv_coinc_angle_U_mix2bb",400,-10,10);
  TH1F *crv_coinc_PEs_U_mix2bb = new TH1F("crv_coinc_PEs_U_mix2bb","crv_coinc_PEs_U_mix2bb",400,0,4000);
  TH1F *crv_coinc_nHits_U_mix2bb = new TH1F("crv_coinc_nHits_U_mix2bb","crv_coinc_nHits_U_mix2bb",70,0,70);
  TH1F *crv_coinc_deltaT_U_mix2bb = new TH1F("crv_coinc_deltaT_U_mix2bb","crv_coinc_deltaT_U_mix2bb",200,-1600,1800);
  TH1F *crv_PEs_per_hit_U_mix2bb = new TH1F("crv_PEs_per_hit_U_mix2bb","crv_PEs_per_hit_U_mix2bb",100,0,160);


  TH1F *crv_coinc_angle_D_cosmic = new TH1F("crv_coinc_angle_D_cosmic","crv_coinc_angle_D_cosmic",400,-10,10);
  TH1F *crv_coinc_PEs_D_cosmic = new TH1F("crv_coinc_PEs_D_cosmic","crv_coinc_PEs_D_cosmic",400,0,4000);
  TH1F *crv_coinc_nHits_D_cosmic = new TH1F("crv_coinc_nHits_D_cosmic","crv_coinc_nHits_D_cosmic",70,0,70);
  TH1F *crv_coinc_deltaT_D_cosmic = new TH1F("crv_coinc_deltaT_D_cosmic","crv_coinc_deltaT_D_cosmic",200,-1600,1800);
  TH1F *crv_PEs_per_hit_D_cosmic = new TH1F("crv_PEs_per_hit_D_cosmic","crv_PEs_per_hit_D_cosmic",100,0,160);

  TH1F *crv_coinc_angle_D_mix2bb = new TH1F("crv_coinc_angle_D_mix2bb","crv_coinc_angle_D_mix2bb",400,-10,10);
  TH1F *crv_coinc_PEs_D_mix2bb = new TH1F("crv_coinc_PEs_D_mix2bb","crv_coinc_PEs_D_mix2bb",400,0,4000);
  TH1F *crv_coinc_nHits_D_mix2bb = new TH1F("crv_coinc_nHits_D_mix2bb","crv_coinc_nHits_D_mix2bb",70,0,70);
  TH1F *crv_coinc_deltaT_D_mix2bb = new TH1F("crv_coinc_deltaT_D_mix2bb","crv_coinc_deltaT_D_mix2bb",200,-1600,1800);
  TH1F *crv_PEs_per_hit_D_mix2bb = new TH1F("crv_PEs_per_hit_D_mix2bb","crv_PEs_per_hit_D_mix2bb",100,0,160);

  TH1F *crv_coinc_angle_C_cosmic = new TH1F("crv_coinc_angle_C_cosmic","crv_coinc_angle_C_cosmic",400,-10,10);
  TH1F *crv_coinc_PEs_C_cosmic = new TH1F("crv_coinc_PEs_C_cosmic","crv_coinc_PEs_C_cosmic",400,0,4000);
  TH1F *crv_coinc_nHits_C_cosmic = new TH1F("crv_coinc_nHits_C_cosmic","crv_coinc_nHits_C_cosmic",70,0,70);
  TH1F *crv_coinc_deltaT_C_cosmic = new TH1F("crv_coinc_deltaT_C_cosmic","crv_coinc_deltaT_C_cosmic",200,-1600,1800);
  TH1F *crv_PEs_per_hit_C_cosmic = new TH1F("crv_PEs_per_hit_C_cosmic","crv_PEs_per_hit_C_cosmic",100,0,160);

  TH1F *crv_coinc_angle_C_mix2bb = new TH1F("crv_coinc_angle_C_mix2bb","crv_coinc_angle_C_mix2bb",400,-10,10);
  TH1F *crv_coinc_PEs_C_mix2bb = new TH1F("crv_coinc_PEs_C_mix2bb","crv_coinc_PEs_C_mix2bb",400,0,4000);
  TH1F *crv_coinc_nHits_C_mix2bb = new TH1F("crv_coinc_nHits_C_mix2bb","crv_coinc_nHits_C_mix2bb",70,0,70);
  TH1F *crv_coinc_deltaT_C_mix2bb = new TH1F("crv_coinc_deltaT_C_mix2bb","crv_coinc_deltaT_C_mix2bb",200,-1600,1800);
  TH1F *crv_PEs_per_hit_C_mix2bb = new TH1F("crv_PEs_per_hit_C_mix2bb","crv_PEs_per_hit_C_mix2bb",100,0,160);
  
  TH1F *crv_coinc_PEs_R1_cosmic = new TH1F("crv_coinc_PEs_R1_cosmic","crv_coinc_PEs_R1_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_R2_cosmic	= new TH1F("crv_coinc_PEs_R2_cosmic","crv_coinc_PEs_R2_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_R3_cosmic	= new TH1F("crv_coinc_PEs_R3_cosmic","crv_coinc_PEs_R3_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_R4_cosmic	= new TH1F("crv_coinc_PEs_R4_cosmic","crv_coinc_PEs_R4_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_R5_cosmic	= new TH1F("crv_coinc_PEs_R5_cosmic","crv_coinc_PEs_R5_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_R6_cosmic = new TH1F("crv_coinc_PEs_R6_cosmic","crv_coinc_PEs_R6_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_L1_cosmic	= new TH1F("crv_coinc_PEs_L1_cosmic","crv_coinc_PEs_L1_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_L2_cosmic = new TH1F("crv_coinc_PEs_L2_cosmic","crv_coinc_PEs_L2_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_L3_cosmic = new TH1F("crv_coinc_PEs_L3_cosmic","crv_coinc_PEs_L3_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_T1_cosmic = new TH1F("crv_coinc_PEs_T1_cosmic","crv_coinc_PEs_T1_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_T2_cosmic = new TH1F("crv_coinc_PEs_T2_cosmic","crv_coinc_PEs_T2_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_T3_cosmic = new TH1F("crv_coinc_PEs_T3_cosmic","crv_coinc_PEs_T3_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_T4_cosmic = new TH1F("crv_coinc_PEs_T4_cosmic","crv_coinc_PEs_T4_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_T5_cosmic = new TH1F("crv_coinc_PEs_T5_cosmic","crv_coinc_PEs_T5_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_E1_cosmic = new TH1F("crv_coinc_PEs_E1_cosmic","crv_coinc_PEs_E1_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_E2_cosmic = new TH1F("crv_coinc_PEs_E2_cosmic","crv_coinc_PEs_E2_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_U1_cosmic = new TH1F("crv_coinc_PEs_U1_cosmic","crv_coinc_PEs_U1_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_D1_cosmic = new TH1F("crv_coinc_PEs_D1_cosmic","crv_coinc_PEs_D1_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_D2_cosmic = new TH1F("crv_coinc_PEs_D2_cosmic","crv_coinc_PEs_D2_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_D3_cosmic = new TH1F("crv_coinc_PEs_D3_cosmic","crv_coinc_PEs_D3_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_D4_cosmic = new TH1F("crv_coinc_PEs_D4_cosmic","crv_coinc_PEs_D4_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_C1_cosmic = new TH1F("crv_coinc_PEs_C1_cosmic","crv_coinc_PEs_C1_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_C2_cosmic = new TH1F("crv_coinc_PEs_C2_cosmic","crv_coinc_PEs_C2_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_C3_cosmic = new TH1F("crv_coinc_PEs_C3_cosmic","crv_coinc_PEs_C3_cosmic",400,0,4000);
  TH1F *crv_coinc_PEs_C4_cosmic = new TH1F("crv_coinc_PEs_C4_cosmic","crv_coinc_PEs_C4_cosmic",400,0,4000);

  // ask yuri to add variable that gets these submodules. 
  //mix2bb
  TH1F *crv_coinc_PEs_R1_mix2bb = new TH1F("crv_coinc_PEs_R1_mix2bb","crv_coinc_PEs_R1_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_R2_mix2bb = new TH1F("crv_coinc_PEs_R2_mix2bb","crv_coinc_PEs_R2_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_R3_mix2bb = new TH1F("crv_coinc_PEs_R3_mix2bb","crv_coinc_PEs_R3_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_R4_mix2bb = new TH1F("crv_coinc_PEs_R4_mix2bb","crv_coinc_PEs_R4_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_R5_mix2bb = new TH1F("crv_coinc_PEs_R5_mix2bb","crv_coinc_PEs_R5_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_R6_mix2bb = new TH1F("crv_coinc_PEs_R6_mix2bb","crv_coinc_PEs_R6_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_L1_mix2bb = new TH1F("crv_coinc_PEs_L1_mix2bb","crv_coinc_PEs_L1_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_L2_mix2bb = new TH1F("crv_coinc_PEs_L2_mix2bb","crv_coinc_PEs_L2_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_L3_mix2bb = new TH1F("crv_coinc_PEs_L3_mix2bb","crv_coinc_PEs_L3_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_T1_mix2bb = new TH1F("crv_coinc_PEs_T1_mix2bb","crv_coinc_PEs_T1_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_T2_mix2bb = new TH1F("crv_coinc_PEs_T2_mix2bb","crv_coinc_PEs_T2_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_T3_mix2bb = new TH1F("crv_coinc_PEs_T3_mix2bb","crv_coinc_PEs_T3_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_T4_mix2bb = new TH1F("crv_coinc_PEs_T4_mix2bb","crv_coinc_PEs_T4_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_T5_mix2bb = new TH1F("crv_coinc_PEs_T5_mix2bb","crv_coinc_PEs_T5_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_E1_mix2bb = new TH1F("crv_coinc_PEs_E1_mix2bb","crv_coinc_PEs_E1_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_E1_mix2bb_wide = new TH1F("crv_coinc_PEs_E1_mix2bb_wide","crv_coinc_PEs_E1_mix2bb_wide",1700,0,17000);
  TH1F *crv_coinc_PEs_E2_mix2bb = new TH1F("crv_coinc_PEs_E2_mix2bb","crv_coinc_PEs_E2_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_E2_mix2bb_wide = new TH1F("crv_coinc_PEs_E2_mix2bb_wide","crv_coinc_PEs_E2_mix2bb_wide",1700,0,17000);
  TH1F *crv_coinc_PEs_U1_mix2bb = new TH1F("crv_coinc_PEs_U1_mix2bb","crv_coinc_PEs_U1_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_D1_mix2bb = new TH1F("crv_coinc_PEs_D1_mix2bb","crv_coinc_PEs_D1_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_D2_mix2bb = new TH1F("crv_coinc_PEs_D2_mix2bb","crv_coinc_PEs_D2_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_D3_mix2bb = new TH1F("crv_coinc_PEs_D3_mix2bb","crv_coinc_PEs_D3_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_D4_mix2bb = new TH1F("crv_coinc_PEs_D4_mix2bb","crv_coinc_PEs_D4_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_C1_mix2bb = new TH1F("crv_coinc_PEs_C1_mix2bb","crv_coinc_PEs_C1_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_C2_mix2bb = new TH1F("crv_coinc_PEs_C2_mix2bb","crv_coinc_PEs_C2_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_C3_mix2bb = new TH1F("crv_coinc_PEs_C3_mix2bb","crv_coinc_PEs_C3_mix2bb",400,0,4000);
  TH1F *crv_coinc_PEs_C4_mix2bb = new TH1F("crv_coinc_PEs_C4_mix2bb","crv_coinc_PEs_C4_mix2bb",400,0,4000);

  TH2F *crv_coinc_PEs_vs_angle_R1_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_R1_mix2bb","crv_coinc_PEs_vs_angle_R1_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_R2_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_R2_mix2bb","crv_coinc_PEs_vs_angle_R2_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_R3_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_R3_mix2bb","crv_coinc_PEs_vs_angle_R3_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_R4_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_R4_mix2bb","crv_coinc_PEs_vs_angle_R4_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_R5_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_R5_mix2bb","crv_coinc_PEs_vs_angle_R5_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_R6_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_R6_mix2bb","crv_coinc_PEs_vs_angle_R6_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_L1_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_L1_mix2bb","crv_coinc_PEs_vs_angle_L1_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_L2_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_L2_mix2bb","crv_coinc_PEs_vs_angle_L2_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_L3_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_L3_mix2bb","crv_coinc_PEs_vs_angle_L3_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_T1_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_T1_mix2bb","crv_coinc_PEs_vs_angle_T1_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_T2_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_T2_mix2bb","crv_coinc_PEs_vs_angle_T2_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_T3_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_T3_mix2bb","crv_coinc_PEs_vs_angle_T3_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_T4_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_T4_mix2bb","crv_coinc_PEs_vs_angle_T4_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_T5_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_T5_mix2bb","crv_coinc_PEs_vs_angle_T5_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_E1_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_E1_mix2bb","crv_coinc_PEs_vs_angle_E1_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_E2_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_E2_mix2bb","crv_coinc_PEs_vs_angle_E2_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_U1_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_U1_mix2bb","crv_coinc_PEs_vs_angle_U1_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_D1_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_D1_mix2bb","crv_coinc_PEs_vs_angle_D1_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_D2_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_D2_mix2bb","crv_coinc_PEs_vs_angle_D2_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_D3_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_D3_mix2bb","crv_coinc_PEs_vs_angle_D3_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_D4_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_D4_mix2bb","crv_coinc_PEs_vs_angle_D4_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_C1_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_C1_mix2bb","crv_coinc_PEs_vs_angle_C1_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_C2_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_C2_mix2bb","crv_coinc_PEs_vs_angle_C2_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_C3_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_C3_mix2bb","crv_coinc_PEs_vs_angle_C3_mix2bb",400,0,4000,400,-10,10);
  TH2F *crv_coinc_PEs_vs_angle_C4_mix2bb = new TH2F("crv_coinc_PEs_vs_angle_C4_mix2bb","crv_coinc_PEs_vs_angle_C4_mix2bb",400,0,4000,400,-10,10);
  
  TH1F *crv_coinc_angle_R1_cosmic = new TH1F("crv_coinc_angle_R1_cosmic","crv_coinc_angle_R1_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_R2_cosmic = new TH1F("crv_coinc_angle_R2_cosmic","crv_coinc_angle_R2_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_R3_cosmic = new TH1F("crv_coinc_angle_R3_cosmic","crv_coinc_angle_R3_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_R4_cosmic = new TH1F("crv_coinc_angle_R4_cosmic","crv_coinc_angle_R4_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_R5_cosmic = new TH1F("crv_coinc_angle_R5_cosmic","crv_coinc_angle_R5_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_R6_cosmic = new TH1F("crv_coinc_angle_R6_cosmic","crv_coinc_angle_R6_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_L1_cosmic = new TH1F("crv_coinc_angle_L1_cosmic","crv_coinc_angle_L1_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_L2_cosmic = new TH1F("crv_coinc_angle_L2_cosmic","crv_coinc_angle_L2_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_L3_cosmic = new TH1F("crv_coinc_angle_L3_cosmic","crv_coinc_angle_L3_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_T1_cosmic = new TH1F("crv_coinc_angle_T1_cosmic","crv_coinc_angle_T1_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_T2_cosmic = new TH1F("crv_coinc_angle_T2_cosmic","crv_coinc_angle_T2_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_T3_cosmic = new TH1F("crv_coinc_angle_T3_cosmic","crv_coinc_angle_T3_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_T4_cosmic = new TH1F("crv_coinc_angle_T4_cosmic","crv_coinc_angle_T4_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_T5_cosmic = new TH1F("crv_coinc_angle_T5_cosmic","crv_coinc_angle_T5_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_E1_cosmic = new TH1F("crv_coinc_angle_E1_cosmic","crv_coinc_angle_E1_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_E2_cosmic = new TH1F("crv_coinc_angle_E2_cosmic","crv_coinc_angle_E2_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_U1_cosmic = new TH1F("crv_coinc_angle_U1_cosmic","crv_coinc_angle_U1_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_D1_cosmic = new TH1F("crv_coinc_angle_D1_cosmic","crv_coinc_angle_D1_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_D2_cosmic = new TH1F("crv_coinc_angle_D2_cosmic","crv_coinc_angle_D2_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_D3_cosmic = new TH1F("crv_coinc_angle_D3_cosmic","crv_coinc_angle_D3_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_D4_cosmic = new TH1F("crv_coinc_angle_D4_cosmic","crv_coinc_angle_D4_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_C1_cosmic = new TH1F("crv_coinc_angle_C1_cosmic","crv_coinc_angle_C1_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_C2_cosmic = new TH1F("crv_coinc_angle_C2_cosmic","crv_coinc_angle_C2_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_C3_cosmic = new TH1F("crv_coinc_angle_C3_cosmic","crv_coinc_angle_C3_cosmic",400,-10,10);
  TH1F *crv_coinc_angle_C4_cosmic = new TH1F("crv_coinc_angle_C4_cosmic","crv_coinc_angle_C4_cosmic",400,-10,10);

  TH1F *crv_coinc_angle_R1_mix2bb = new TH1F("crv_coinc_angle_R1_mix2bb","crv_coinc_angle_R1_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_R2_mix2bb = new TH1F("crv_coinc_angle_R2_mix2bb","crv_coinc_angle_R2_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_R3_mix2bb = new TH1F("crv_coinc_angle_R3_mix2bb","crv_coinc_angle_R3_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_R4_mix2bb = new TH1F("crv_coinc_angle_R4_mix2bb","crv_coinc_angle_R4_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_R5_mix2bb = new TH1F("crv_coinc_angle_R5_mix2bb","crv_coinc_angle_R5_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_R6_mix2bb = new TH1F("crv_coinc_angle_R6_mix2bb","crv_coinc_angle_R6_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_L1_mix2bb = new TH1F("crv_coinc_angle_L1_mix2bb","crv_coinc_angle_L1_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_L2_mix2bb = new TH1F("crv_coinc_angle_L2_mix2bb","crv_coinc_angle_L2_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_L3_mix2bb = new TH1F("crv_coinc_angle_L3_mix2bb","crv_coinc_angle_L3_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_T1_mix2bb = new TH1F("crv_coinc_angle_T1_mix2bb","crv_coinc_angle_T1_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_T2_mix2bb = new TH1F("crv_coinc_angle_T2_mix2bb","crv_coinc_angle_T2_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_T3_mix2bb = new TH1F("crv_coinc_angle_T3_mix2bb","crv_coinc_angle_T3_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_T4_mix2bb = new TH1F("crv_coinc_angle_T4_mix2bb","crv_coinc_angle_T4_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_T5_mix2bb = new TH1F("crv_coinc_angle_T5_mix2bb","crv_coinc_angle_T5_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_E1_mix2bb = new TH1F("crv_coinc_angle_E1_mix2bb","crv_coinc_angle_E1_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_E2_mix2bb = new TH1F("crv_coinc_angle_E2_mix2bb","crv_coinc_angle_E2_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_U1_mix2bb = new TH1F("crv_coinc_angle_U1_mix2bb","crv_coinc_angle_U1_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_D1_mix2bb = new TH1F("crv_coinc_angle_D1_mix2bb","crv_coinc_angle_D1_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_D2_mix2bb = new TH1F("crv_coinc_angle_D2_mix2bb","crv_coinc_angle_D2_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_D3_mix2bb = new TH1F("crv_coinc_angle_D3_mix2bb","crv_coinc_angle_D3_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_D4_mix2bb = new TH1F("crv_coinc_angle_D4_mix2bb","crv_coinc_angle_D4_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_C1_mix2bb = new TH1F("crv_coinc_angle_C1_mix2bb","crv_coinc_angle_C1_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_C2_mix2bb = new TH1F("crv_coinc_angle_C2_mix2bb","crv_coinc_angle_C2_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_C3_mix2bb = new TH1F("crv_coinc_angle_C3_mix2bb","crv_coinc_angle_C3_mix2bb",400,-10,10);
  TH1F *crv_coinc_angle_C4_mix2bb = new TH1F("crv_coinc_angle_C4_mix2bb","crv_coinc_angle_C4_mix2bb",400,-10,10);

  TH1F *h_sector_number_coincs = new TH1F("h_sector_number_coincs","h_sector_number_coincs",27,-1,26);
  TH1F *h_sector_number_matched = new TH1F("h_sector_number_matched","h_sector_number_matched",27,-1,26);
  
  std::cout << "A" << std::endl;
  
  while(myReader_cosmic.Next()){

    float trkfit_mom_R = *my_trkfit_mom_R_cosmic;
    float trkfit_time = *my_trkfit_time_cosmic;
    int pdg_parent = *my_pdg_parent_cosmic;
    int pdg_child = *my_pdg_child_cosmic;
    int event_num = *my_event_num_cosmic;
    int event_subrun = *my_event_subrun_cosmic;
    std::vector<mu2e::CrvHitInfoReco> crvcoincs = *my_crvcoincs_cosmic;
    //float pdg_parent_mom = *my_pdg_parent_mom_cosmic;
    std::vector<mu2e::CrvHitInfoMC> crvcoincsmc = *my_crvcoincsmc_cosmic;

    int event = 0;

    //    n_events->Fill(event);
    
    if (trkfit_mom_R > 85)// && trkfit_mom_R < 200)
      {

	bool considerEvent = false;
	int size = 0;
	for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++) {
	  
	  mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(crvcoinc_index);
	  mu2e::CrvHitInfoMC crvcoincmc = crvcoincsmc.at(crvcoinc_index);
	  
	  if (crvcoinc.timeStart > t_i_start && crvcoinc.timeStart < t_f_start && crvcoinc.timeEnd < t_f_end)
	    size++;
	}
	
	//	if (size == crvcoincs.size())
	//{
	//  considerEvent = true;
	//}

	considerEvent = true;
	
	float threshold = 8;
	
	for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++) {
	  //h_sector_number_coincs->Fill(sector_number);
	  mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(crvcoinc_index);
	  mu2e::CrvHitInfoMC crvcoincmc = crvcoincsmc.at(crvcoinc_index);
	  
	  bool passCRV = false;
	  
	  float PEsInSide0[4] = {0,0,0,0};
	  float PEsInSide1[4] = {0,0,0,0};
	  
	  for (int i_side = 0; i_side < mu2e::CRVId::nSidesPerBar; i_side++)
	    {
	      
	      for (int i_layer = 0; i_layer < mu2e::CRVId::nLayers; i_layer++)
		{
		  // Calculate layer/side index	
		  int layerSideIndex = i_layer * mu2e::CRVId::nSidesPerBar + i_side;
		  // Get sidePEsPerLayer      
		  float sidePEsPerLayer = crvcoinc.sidePEsPerLayer[layerSideIndex];

		  if(i_side==0)
		    PEsInSide0[i_layer] = sidePEsPerLayer;
		  else
		    PEsInSide1[i_layer] = sidePEsPerLayer;
		  
		  // Get PEsPerLayer                                                      
		  float PEsPerLayer = crvcoinc.PEsPerLayer[i_layer];
		}
	      
	    }

	  int n0 = sizeof(PEsInSide0) / sizeof(PEsInSide0[0]);
	  int n1 = sizeof(PEsInSide1) / sizeof(PEsInSide1[0]);


	  std::sort(PEsInSide0, PEsInSide0 + n0);
	  std::sort(PEsInSide1, PEsInSide1 + n1);
		  
	  float z = crvcoincmc.pos.Z();
	  float y = crvcoincmc.pos.Y();
	  float x = crvcoincmc.pos.X();
	  float angle = crvcoinc.angle;
	  float PEs = crvcoinc.PEs;
	 
	  if (crvcoinc.sectorType == 3)
	    {
	       if (considerEvent == true && passCRV == false)
                {

                  if (SectorBoundary::S9_zmin() < z && z < SectorBoundary::S9_zmax() && x > SectorBoundary::S9_xmin() && x < SectorBoundary::S9_xmax() && SectorBoundary::S9_ymin() < y && y < SectorBoundary::S9_ymax())
                    {
		      //h_sector_number_matched->Fill(11);
		      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
                        {
			  crv_coinc_PEs_T1_cosmic->Fill(PEs);
			  crv_coinc_angle_T1_cosmic->Fill(angle);
			  
			  crv_coinc_angle_T_cosmic->Fill(crvcoinc.angle);
			  crv_coinc_PEs_T_cosmic->Fill(crvcoinc.PEs);
			  crv_coinc_nHits_T_cosmic->Fill(crvcoinc.nHits);
			  crv_coinc_deltaT_T_cosmic->Fill(crvcoinc.time - trkfit_time);
			  crv_PEs_per_hit_T_cosmic->Fill(crvcoinc.PEs/crvcoinc.nHits);
			}
		    }
		  else
		    {
		      if ((PEsInSide0[1] > threshold || PEsInSide1[1] > threshold))
                        {

			  crv_coinc_angle_T_cosmic->Fill(crvcoinc.angle);
                          crv_coinc_PEs_T_cosmic->Fill(crvcoinc.PEs);
                          crv_coinc_nHits_T_cosmic->Fill(crvcoinc.nHits);
                          crv_coinc_deltaT_T_cosmic->Fill(crvcoinc.time - trkfit_time);
                          crv_PEs_per_hit_T_cosmic->Fill(crvcoinc.PEs/crvcoinc.nHits);
			  if (SectorBoundary::S10_zmin() < z && z < SectorBoundary::S10_zmax() && x > SectorBoundary::S10_xmin() && x < SectorBoundary::S10_xmax() && SectorBoundary::S10_ymin() < y && y < SectorBoundary::S10_ymax())
			    {
			      //h_sector_number_matched->Fill(12);
			      crv_coinc_PEs_T2_cosmic->Fill(PEs);
			      crv_coinc_angle_T2_cosmic->Fill(angle);
			    }
			  else if (SectorBoundary::S11_zmin() < z && z < SectorBoundary::S11_zmax() && x > SectorBoundary::S11_xmin() && x < SectorBoundary::S11_xmax() && SectorBoundary::S11_ymin() < y && y < SectorBoundary::S11_ymax())
			    {
			      //h_sector_number_matched->Fill(13);
			      crv_coinc_PEs_T3_cosmic->Fill(PEs);
			      crv_coinc_angle_T3_cosmic->Fill(angle);
			    }
			  else if (SectorBoundary::S12_zmin() < z && z < SectorBoundary::S12_zmax() && x > SectorBoundary::S12_xmin() && x < SectorBoundary::S12_xmax() && SectorBoundary::S12_ymin() < y && y < SectorBoundary::S12_ymax())
			    {

			      //h_sector_number_matched->Fill(14);
			      crv_coinc_PEs_T4_cosmic->Fill(PEs);
			      crv_coinc_angle_T4_cosmic->Fill(angle);
			    }
			  else if (SectorBoundary::S13_zmin() < z && z < SectorBoundary::S13_zmax() && x > SectorBoundary::S13_xmin() && x < SectorBoundary::S13_xmax() && SectorBoundary::S13_ymin() < y && y < SectorBoundary::S13_ymax())
			    {
			      //h_sector_number_matched->Fill(15);
			      crv_coinc_PEs_T5_cosmic->Fill(PEs);
			      crv_coinc_angle_T5_cosmic->Fill(angle);
			    }
			}
		    }
		}
	    }
	  else if (crvcoinc.sectorType == 4)
	    {
	      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
                    {
		      if (considerEvent== true && passCRV == false)
			{
			  
			  crv_coinc_angle_Ext_cosmic->Fill(crvcoinc.angle);
			  crv_coinc_PEs_Ext_cosmic->Fill(crvcoinc.PEs);
			  crv_coinc_nHits_Ext_cosmic->Fill(crvcoinc.nHits);
			  crv_coinc_deltaT_Ext_cosmic->Fill(crvcoinc.time - trkfit_time);
			  crv_PEs_per_hit_Ext_cosmic->Fill(crvcoinc.PEs/crvcoinc.nHits);
			}
		      
		      if (considerEvent== true && passCRV == false)
			{
			  
			  if (SectorBoundary::S14_zmin() < z && z < SectorBoundary::S14_zmax() && x > SectorBoundary::S14_xmin() && x < SectorBoundary::S14_xmax() && SectorBoundary::S14_ymin() < y && y < SectorBoundary::S14_ymax())
			    {
			      //h_sector_number_matched->Fill(16);
			      crv_coinc_PEs_E1_cosmic->Fill(PEs);
			      crv_coinc_angle_E1_cosmic->Fill(angle);
			    }
			  else if (SectorBoundary::S15_zmin() < z && z < SectorBoundary::S15_zmax() && x > SectorBoundary::S15_xmin() && x < SectorBoundary::S15_xmax() && SectorBoundary::S15_ymin() < y && y < SectorBoundary::S15_ymax())
			    {
			      //h_sector_number_matched->Fill(17);
			      crv_coinc_PEs_E2_cosmic->Fill(PEs);
			      crv_coinc_angle_E2_cosmic->Fill(angle);
			    }
			}
		    }
	    }
	  else if (crvcoinc.sectorType == 1)
	    {
	      if ((PEsInSide0[1] > threshold || PEsInSide1[1] > threshold))
		{
	      
		  if (considerEvent== true && passCRV == false)
		    {
		      
		      crv_coinc_angle_R_cosmic->Fill(crvcoinc.angle);
		      crv_coinc_PEs_R_cosmic->Fill(crvcoinc.PEs);
		      crv_coinc_nHits_R_cosmic->Fill(crvcoinc.nHits);
		      crv_coinc_deltaT_R_cosmic->Fill(crvcoinc.time - trkfit_time);
		      crv_PEs_per_hit_R_cosmic->Fill(crvcoinc.PEs/crvcoinc.nHits);
		    }
		  if (considerEvent == true && passCRV == false)
		    {
		      
		      if (SectorBoundary::S0_zmin() < z && z <SectorBoundary::S0_zmax() && x >SectorBoundary::S0_xmin() && x < SectorBoundary::S0_xmax() && SectorBoundary::S0_ymin() < y && y < SectorBoundary::S0_ymax())
			{
			  //h_sector_number_matched->Fill(2);
			  crv_coinc_PEs_R1_cosmic->Fill(PEs);
			  crv_coinc_angle_R1_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S1_zmin() < z && z < SectorBoundary::S1_zmax() && x > SectorBoundary::S1_xmin() && x < SectorBoundary::S1_xmax() && SectorBoundary::S1_ymin() < y && y < SectorBoundary::S1_ymax())
			{
			  //h_sector_number_matched->Fill(3);
			  crv_coinc_PEs_R2_cosmic->Fill(PEs);
			  crv_coinc_angle_R2_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S2_zmin() < z && z < SectorBoundary::S2_zmax() && x > SectorBoundary::S2_xmin() && x < SectorBoundary::S2_xmax() && SectorBoundary::S2_ymin() < y && y < SectorBoundary::S2_ymax())
			{
			  //h_sector_number_matched->Fill(4);
			  crv_coinc_PEs_R3_cosmic->Fill(PEs);
			  crv_coinc_angle_R3_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S3_zmin() < z && z < SectorBoundary::S3_zmax() && x > SectorBoundary::S3_xmin() && x < SectorBoundary::S3_xmax() && SectorBoundary::S3_ymin() < y && y < SectorBoundary::S3_ymax())
			{
			  //h_sector_number_matched->Fill(5);
			  crv_coinc_PEs_R4_cosmic->Fill(PEs);
			  crv_coinc_angle_R4_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S4_zmin() < z && z < SectorBoundary::S4_zmax() && x > SectorBoundary::S4_xmin() && x < SectorBoundary::S4_xmax() && SectorBoundary::S4_ymin() < y && y < SectorBoundary::S4_ymax())
			{
			  //h_sector_number_matched->Fill(6);
			  crv_coinc_PEs_R5_cosmic->Fill(PEs);
			  crv_coinc_angle_R5_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S5_zmin() < z && z < SectorBoundary::S5_zmax() && x > SectorBoundary::S5_xmin() && x < SectorBoundary::S5_xmax() && SectorBoundary::S5_ymin() < y && y < SectorBoundary::S5_ymax())
			{
			  //h_sector_number_matched->Fill(7);
			  crv_coinc_PEs_R6_cosmic->Fill(PEs);
			  crv_coinc_angle_R6_cosmic->Fill(angle);
			}
		    }
		}
	      
	      
	    }
	  else if (crvcoinc.sectorType == 2)
            {
	      if ((PEsInSide0[1] > threshold || PEsInSide1[1] > threshold))
		{
		  if (considerEvent== true && passCRV == false)
		    {
		      
		      crv_coinc_angle_L_cosmic->Fill(crvcoinc.angle);
		      crv_coinc_PEs_L_cosmic->Fill(crvcoinc.PEs);
		      crv_coinc_nHits_L_cosmic->Fill(crvcoinc.nHits);
		      crv_coinc_deltaT_L_cosmic->Fill(crvcoinc.time - trkfit_time);
		      crv_PEs_per_hit_L_cosmic->Fill(crvcoinc.PEs/crvcoinc.nHits);
		    }
		  
		  if (considerEvent == true && passCRV == false)
		    {
		      
		      if (SectorBoundary::S6_zmin() < z && z < SectorBoundary::S6_zmax() && x > SectorBoundary::S6_xmin() && x < SectorBoundary::S6_xmax() && SectorBoundary::S6_ymin() < y && y < SectorBoundary::S6_ymax())
			{
			  crv_coinc_PEs_L1_cosmic->Fill(PEs);
			  crv_coinc_angle_L1_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S7_zmin() < z && z < SectorBoundary::S7_zmax() && x > SectorBoundary::S7_xmin() && x < SectorBoundary::S7_xmax() && SectorBoundary::S7_ymin() < y && y < SectorBoundary::S7_ymax())
			{
			  crv_coinc_PEs_L2_cosmic->Fill(PEs);
			  crv_coinc_angle_L2_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S8_zmin() < z && z < SectorBoundary::S8_zmax() && x > SectorBoundary::S8_xmin() && x < SectorBoundary::S8_xmax() && SectorBoundary::S8_ymin() < y && y < SectorBoundary::S8_ymax())
			{
			  crv_coinc_PEs_L3_cosmic->Fill(PEs);
			  crv_coinc_angle_L3_cosmic->Fill(angle);
			}
		    }
		}
	    }
	  
	  ///stopped here
         else if (crvcoinc.sectorType == 5)
            {
	      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
		{
		  if (considerEvent== true && passCRV == false)
		    {
		      
		      crv_coinc_angle_U_cosmic->Fill(crvcoinc.angle);
		      crv_coinc_PEs_U_cosmic->Fill(crvcoinc.PEs);
		      crv_coinc_nHits_U_cosmic->Fill(crvcoinc.nHits);
		      crv_coinc_deltaT_U_cosmic->Fill(crvcoinc.time - trkfit_time);
		      crv_PEs_per_hit_U_cosmic->Fill(crvcoinc.PEs/crvcoinc.nHits);
		    }
		  
		  if (considerEvent== true && passCRV == false)
		    {
		      crv_coinc_PEs_U1_cosmic->Fill(PEs);
		      crv_coinc_angle_U1_cosmic->Fill(angle);
		      
		    }
		} 
            }
	 else if (crvcoinc.sectorType == 6)
            {
	      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
		{
		  if (considerEvent== true && passCRV == false)
		    {
		      
		      crv_coinc_angle_D_cosmic->Fill(crvcoinc.angle);
		      crv_coinc_PEs_D_cosmic->Fill(crvcoinc.PEs);
		      crv_coinc_nHits_D_cosmic->Fill(crvcoinc.nHits);
		      crv_coinc_deltaT_D_cosmic->Fill(crvcoinc.time - trkfit_time);
		      crv_PEs_per_hit_D_cosmic->Fill(crvcoinc.PEs/crvcoinc.nHits);
		    }
		  if (considerEvent== true && passCRV == false)
		    {
		      if (SectorBoundary::S17_zmin() < z && z < SectorBoundary::S17_zmax() && x > SectorBoundary::S17_xmin() && x < SectorBoundary::S17_xmax() && SectorBoundary::S17_ymin() < y && y < SectorBoundary::S17_ymax())
			{
			  crv_coinc_PEs_D1_cosmic->Fill(PEs);
			  crv_coinc_angle_D1_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S18_zmin() < z && z < SectorBoundary::S18_zmax() && x > SectorBoundary::S18_xmin() && x < SectorBoundary::S18_xmax() && SectorBoundary::S18_ymin() < y && y < SectorBoundary::S18_ymax())
			{
			  crv_coinc_PEs_D2_cosmic->Fill(PEs);
			  crv_coinc_angle_D2_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S19_zmin() < z && z < SectorBoundary::S19_zmax() && x > SectorBoundary::S19_xmin() && x < SectorBoundary::S19_xmax() && SectorBoundary::S19_ymin() < y && y < SectorBoundary::S19_ymax())
			{
			  crv_coinc_PEs_D3_cosmic->Fill(PEs);
			  crv_coinc_angle_D3_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S20_zmin() < z && z < SectorBoundary::S20_zmax() && x > SectorBoundary::S20_xmin() && x < SectorBoundary::S20_xmax() && SectorBoundary::S20_ymin() < y && y < SectorBoundary::S20_ymax())
			{
			  crv_coinc_PEs_D4_cosmic->Fill(PEs);
			  crv_coinc_angle_D4_cosmic->Fill(angle);
			}
		    }
		}
            }
	 else if (crvcoinc.sectorType == 9)
            {
	      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
		{
		  if (considerEvent== true && passCRV == false)
		    {
		      
		      crv_coinc_angle_C_cosmic->Fill(crvcoinc.angle);
		      crv_coinc_PEs_C_cosmic->Fill(crvcoinc.PEs);
		      crv_coinc_nHits_C_cosmic->Fill(crvcoinc.nHits);
		      crv_coinc_deltaT_C_cosmic->Fill(crvcoinc.time - trkfit_time);
		      crv_PEs_per_hit_C_cosmic->Fill(crvcoinc.PEs/crvcoinc.nHits);
		    }
		  
		  if (considerEvent== true && passCRV == false)
		    {
		      if (SectorBoundary::S21_zmin() < z && z < SectorBoundary::S21_zmax() && x > SectorBoundary::S21_xmin() && x < SectorBoundary::S21_xmax() && SectorBoundary::S21_ymin() < y && y < SectorBoundary::S21_ymax())
			{
			  crv_coinc_PEs_C1_cosmic->Fill(PEs);
			  crv_coinc_angle_C1_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S22_zmin() < z && z < SectorBoundary::S22_zmax() && x > SectorBoundary::S22_xmin() && x < SectorBoundary::S22_xmax() && SectorBoundary::S22_ymin() < y && y < SectorBoundary::S22_ymax())
			{
			  crv_coinc_PEs_C2_cosmic->Fill(PEs);
			  crv_coinc_angle_C2_cosmic->Fill(angle);
			}
		      else if (SectorBoundary::S23_zmin() < z && z < SectorBoundary::S23_zmax() && x > SectorBoundary::S23_xmin() && x < SectorBoundary::S23_xmax() && SectorBoundary::S23_ymin() < y && y < SectorBoundary::S23_ymax())
			{
			  crv_coinc_PEs_C3_cosmic->Fill(PEs);
			  crv_coinc_angle_C3_cosmic->Fill(angle);
			  
			}
		      else if (SectorBoundary::S24_zmin() < z && z < SectorBoundary::S24_zmax() && x > SectorBoundary::S24_xmin()&& x < SectorBoundary::S24_xmax() && SectorBoundary::S24_ymin() < y && y < SectorBoundary::S24_ymax())
			{
			  crv_coinc_PEs_C4_cosmic->Fill(PEs);
			  crv_coinc_angle_C4_cosmic->Fill(angle);
			}
		    }
		}
	    }
	  
	  
	  
	  
	  
	}
      }
  }
  
  std::cout << "B" << std::endl;
  
  // mix2bb
  TTreeReader myReader_mix2bb("outTree",fin_mix2bb);

  TTreeReaderValue<float> my_trkfit_mom_R_mix2bb(myReader_mix2bb,"trkfit_mom_R");
  TTreeReaderValue<float> my_trkfit_time_mix2bb(myReader_mix2bb,"trkfit_time");
  TTreeReaderValue<int> my_pdg_parent_mix2bb(myReader_mix2bb,"pdg_parent");
  TTreeReaderValue<int> my_pdg_child_mix2bb(myReader_mix2bb,"pdg_child");
  TTreeReaderValue<int> my_event_num_mix2bb(myReader_mix2bb,"event_num");
  TTreeReaderValue<int> my_event_subrun_mix2bb(myReader_mix2bb,"event_subrun");
  TTreeReaderValue<int> my_sector_number(myReader_mix2bb,"sector_number");
  TTreeReaderValue<std::vector<mu2e::CrvHitInfoReco>> my_crvcoincs_mix2bb(myReader_mix2bb,"crvcoincs_reco");
  //  TTreeReaderValue<float> my_pdg_parent_mom_mix2bb(myReader_mix2bb,"pdg_parent_mom");
  TTreeReaderValue<std::vector<mu2e::CrvHitInfoMC>> my_crvcoincsmc_mix2bb(myReader_mix2bb,"crvcoincs_mc");
  //TTreeReaderValue<int> my_nactive_mix2bb(myReader_mix2bb,"nactive");
  //TTreeReaderValue<float> my_trkqual_mix2bb(myReader_mix2bb,"trkqual");
  //TTreeReaderValue<float> my_lh_maxr_mix2bb(myReader_mix2bb,"lh_maxr");
  //TTreeReaderValue<float> my_lh_d0_mix2bb(myReader_mix2bb,"lh_d0");
  //TTreeReaderValue<float> my_lh_tanDip(myReader_mix2bb,"lh_tanDip");
  
  std::cout << "C" << std::endl;
  
  while(myReader_mix2bb.Next()){


    //    std::cout << "MIX2bb tree" << std::endl;
    
    float trkfit_mom_R = *my_trkfit_mom_R_mix2bb;
    float trkfit_time = *my_trkfit_time_mix2bb;
    int pdg_parent = *my_pdg_parent_mix2bb;
    int pdg_child = *my_pdg_child_mix2bb;
    int event_num = *my_event_num_mix2bb;
    int event_subrun = *my_event_subrun_mix2bb;
    int sector_number = *my_sector_number;
    std::vector<mu2e::CrvHitInfoReco> crvcoincs = *my_crvcoincs_mix2bb;
    //float pdg_parent_mom = *my_pdg_parent_mom_mix2bb;
    //int nactive = *my_nactive_mix2bb;
    //    float trkqual = *my_trkqual_mix2bb;
    //float lh_maxr = *my_lh_maxr_mix2bb;
    //float lh_d0 = *my_lh_d0_mix2bb;
    //float lh_tanDip = *my_lh_tanDip;
    
    std::vector<mu2e::CrvHitInfoMC> crvcoincsmc = *my_crvcoincsmc_mix2bb;

    //    if (trkfit_mom_R > 100 && trkfit_mom_R < 110 && nactive > 20 && trkfit_time > 640 && trkfit_time < 1650 && lh_maxr > 450 && lh_maxr < 650 && lh_d0 < 100 && 0.5577350 < lh_tanDip && lh_tanDip < 1 && trkqual > 0.8 && pdg_child == 11)
    // {

    if (trkfit_mom_R > 85)// && trkfit_mom_R < 200)
      {

	//	h_sector_number->Fill(sector_number);

	h_sector_number_coincs->Fill(sector_number);
	
	bool considerEvent = false;
        int size = 0;
        for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++) {
	  
          mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(crvcoinc_index);
          mu2e::CrvHitInfoMC crvcoincmc = crvcoincsmc.at(crvcoinc_index);
	  
          if (crvcoinc.timeStart > t_i_start && crvcoinc.timeStart < t_f_start && crvcoinc.timeEnd < t_f_end)
            size++;
        }
	
        if (size == crvcoincs.size())
          {
            considerEvent = true;
          }

	considerEvent = true;
        float threshold = 8;
	
	for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++) {

	  
	  mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(crvcoinc_index);
	  mu2e::CrvHitInfoMC crvcoincmc = crvcoincsmc.at(crvcoinc_index);
	  
	  bool passCRV = false;
	  
	  float PEsInSide0[4] = {0,0,0,0};
	  float PEsInSide1[4] = {0,0,0,0};
	  
	  for (int i_side = 0; i_side < mu2e::CRVId::nSidesPerBar; i_side++)
	    {
	      
	      for (int i_layer = 0; i_layer < mu2e::CRVId::nLayers; i_layer++)
		{
		  // Calculate layer/side index	\
		  
		  int layerSideIndex = i_layer * mu2e::CRVId::nSidesPerBar + i_side;
		  // Get sidePEsPerLayer
		  
		  float sidePEsPerLayer = crvcoinc.sidePEsPerLayer[layerSideIndex];
		  
		  if(i_side==0)
		    PEsInSide0[i_layer] = sidePEsPerLayer;
		  else
		    PEsInSide1[i_layer] = sidePEsPerLayer;
		  float PEsPerLayer = crvcoinc.PEsPerLayer[i_layer];
		}
	      
	    }
	  
	  int n0 = sizeof(PEsInSide0) / sizeof(PEsInSide0[0]);
	  int n1 = sizeof(PEsInSide1) / sizeof(PEsInSide1[0]);
	  
	  std::sort(PEsInSide0, PEsInSide0 + n0);
	  std::sort(PEsInSide1, PEsInSide1 + n1);
	  // Get PEsPerLayer                                                      
	  
	  float z = crvcoincmc.pos.Z();
          float y = crvcoincmc.pos.Y();
          float x = crvcoincmc.pos.X();
          float angle = crvcoinc.angle;
          float PEs = crvcoinc.PEs;
	  
	  
	  
	  if (crvcoinc.sectorType == 3)
	    {
	      if (considerEvent == true && passCRV == false)
		{
		  // SectorBoundary::S9
		  if (SectorBoundary::S9_zmin() < z && z < SectorBoundary::S9_zmax() && x > SectorBoundary::S9_xmin() && x < SectorBoundary::S9_xmax() && SectorBoundary::S9_ymin() < y && y < SectorBoundary::S9_ymax())
		    {
		      h_sector_number_matched->Fill(11);
		      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
			{
			  //			  std::cout << "HERE" << std::endl;
			  crv_coinc_PEs_T1_mix2bb->Fill(PEs);
			  crv_coinc_angle_T1_mix2bb->Fill(angle);

			  //COME HERE
			  crv_coinc_PEs_vs_angle_T1_mix2bb->Fill(PEs,angle);
			  crv_coinc_angle_T_mix2bb->Fill(crvcoinc.angle);
			  crv_coinc_PEs_T_mix2bb->Fill(crvcoinc.PEs);
			  crv_coinc_nHits_T_mix2bb->Fill(crvcoinc.nHits);
			  crv_coinc_deltaT_T_mix2bb->Fill(crvcoinc.time - trkfit_time);
			  crv_PEs_per_hit_T_mix2bb->Fill(crvcoinc.PEs/crvcoinc.nHits);
			}
		    }
		  else
		    {


		      // conditions for if in Sectors
		      // h_sector_number_matched->Fill(11);
		      if (SectorBoundary::S10_zmin() < z && z < SectorBoundary::S10_zmax() && x > SectorBoundary::S10_xmin() && x < SectorBoundary::S10_xmax() && SectorBoundary::S10_ymin() < y && y < SectorBoundary::S10_ymax())
			{
			  h_sector_number_matched->Fill(12);
			}
		      if (SectorBoundary::S11_zmin() < z && z < SectorBoundary::S11_zmax() && x > SectorBoundary::S11_xmin() && x < SectorBoundary::S11_xmax() && SectorBoundary::S11_ymin() < y && y < SectorBoundary::S11_ymax())
                        {
                          h_sector_number_matched->Fill(13);
                        }
		      if (SectorBoundary::S12_zmin() < z && z < SectorBoundary::S12_zmax() && x > SectorBoundary::S12_xmin() && x < SectorBoundary::S12_xmax() && SectorBoundary::S12_ymin() < y && y < SectorBoundary::S12_ymax())
                        {
                          h_sector_number_matched->Fill(14);
                        }
		      if (SectorBoundary::S13_zmin() < z && z < SectorBoundary::S13_zmax() && x > SectorBoundary::S13_xmin() && x < SectorBoundary::S13_xmax() && SectorBoundary::S13_ymin() < y && y < SectorBoundary::S13_ymax())
                        {
                          h_sector_number_matched->Fill(15);
                        }

		      
		      if ((PEsInSide0[1] > threshold || PEsInSide1[1] > threshold))
			{
			  
			  
			  crv_coinc_angle_T_mix2bb->Fill(crvcoinc.angle);
			  crv_coinc_PEs_T_mix2bb->Fill(crvcoinc.PEs);
			  crv_coinc_nHits_T_mix2bb->Fill(crvcoinc.nHits);
			  crv_coinc_deltaT_T_mix2bb->Fill(crvcoinc.time - trkfit_time);
			  crv_PEs_per_hit_T_mix2bb->Fill(crvcoinc.PEs/crvcoinc.nHits);
			  
			  if (SectorBoundary::S10_zmin() < z && z < SectorBoundary::S10_zmax() && x > SectorBoundary::S10_xmin() && x < SectorBoundary::S10_xmax() && SectorBoundary::S10_ymin() < y && y < SectorBoundary::S10_ymax())
			    {
			      crv_coinc_PEs_T2_mix2bb->Fill(PEs);
			      crv_coinc_angle_T2_mix2bb->Fill(angle);
			      crv_coinc_PEs_vs_angle_T2_mix2bb->Fill(PEs,angle);
			    }
			  else if (SectorBoundary::S11_zmin() < z && z < SectorBoundary::S11_zmax() && x > SectorBoundary::S11_xmin() && x < SectorBoundary::S11_xmax() && SectorBoundary::S11_ymin() < y && y < SectorBoundary::S11_ymax())
			    {
			  crv_coinc_PEs_T3_mix2bb->Fill(PEs);
			  crv_coinc_angle_T3_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_T3_mix2bb->Fill(PEs,angle);
			    }
			  else if (SectorBoundary::S12_zmin() < z && z < SectorBoundary::S12_zmax() && x > SectorBoundary::S12_xmin() && x < SectorBoundary::S12_xmax() && SectorBoundary::S12_ymin() < y && y < SectorBoundary::S12_ymax())
			    {
			      crv_coinc_PEs_T4_mix2bb->Fill(PEs);
			      crv_coinc_angle_T4_mix2bb->Fill(angle);
			      crv_coinc_PEs_vs_angle_T4_mix2bb->Fill(PEs,angle);
			    }
			  else if (SectorBoundary::S13_zmin() < z && z < SectorBoundary::S13_zmax() && x > SectorBoundary::S13_xmin() && x < SectorBoundary::S13_xmax() && SectorBoundary::S13_ymin() < y && y < SectorBoundary::S13_ymax())
			    {
			      crv_coinc_PEs_T5_mix2bb->Fill(PEs);
			      crv_coinc_angle_T5_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_T5_mix2bb->Fill(PEs,angle);
			    }
			}
		    }
		}
	  
	    }
	  else if (crvcoinc.sectorType == 4)
	    {
	      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
		{
		  if (considerEvent== true && passCRV == false)
		    {
		      crv_coinc_angle_Ext_mix2bb->Fill(crvcoinc.angle);
		      crv_coinc_PEs_Ext_mix2bb->Fill(crvcoinc.PEs);
		      crv_coinc_PEs_Ext_mix2bb_wide->Fill(crvcoinc.PEs);
		      crv_coinc_nHits_Ext_mix2bb->Fill(crvcoinc.nHits);
		      crv_coinc_deltaT_Ext_mix2bb->Fill(crvcoinc.time - trkfit_time);
		      crv_PEs_per_hit_Ext_mix2bb->Fill(crvcoinc.PEs/crvcoinc.nHits);
		    }
		  
		  if (considerEvent== true && passCRV == false)
		    {

		      
		      
		      if (SectorBoundary::S14_zmin() < z && z < SectorBoundary::S14_zmax() && x > SectorBoundary::S14_xmin() && x < SectorBoundary::S14_xmax() && SectorBoundary::S14_ymin() < y && y < SectorBoundary::S14_ymax())
			{
			  h_sector_number_matched->Fill(16);
			  //			  std::cout << "HERE2 = " << PEs <<  std::endl;
			  crv_coinc_PEs_E1_mix2bb->Fill(PEs);
			  crv_coinc_PEs_E1_mix2bb_wide->Fill(PEs);
			  crv_coinc_angle_E1_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_E1_mix2bb->Fill(PEs,angle);
			}
		      else if (SectorBoundary::S15_zmin() < z && z < SectorBoundary::S15_zmax() && x > SectorBoundary::S15_xmin() && x < SectorBoundary::S15_xmax() && SectorBoundary::S15_ymin() < y && y < SectorBoundary::S15_ymax())
			{
			  h_sector_number_matched->Fill(17);
			  crv_coinc_PEs_E2_mix2bb->Fill(PEs);
			  crv_coinc_PEs_E2_mix2bb_wide->Fill(PEs);
			  crv_coinc_angle_E2_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_E2_mix2bb->Fill(PEs,angle);
			}
		    }
		}
	      
	    }
	  else if (crvcoinc.sectorType == 1)
	    {
	      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
		{
		  if (considerEvent== true && passCRV == false)
		    {
		      crv_coinc_angle_R_mix2bb->Fill(crvcoinc.angle);
		      crv_coinc_PEs_R_mix2bb->Fill(crvcoinc.PEs);
		      crv_coinc_nHits_R_mix2bb->Fill(crvcoinc.nHits);
		      crv_coinc_deltaT_R_mix2bb->Fill(crvcoinc.time - trkfit_time);
		      crv_PEs_per_hit_R_mix2bb->Fill(crvcoinc.PEs/crvcoinc.nHits);
		    }
		  
	      if (considerEvent == true && passCRV == false)
		{
		  
		  if (SectorBoundary::S0_zmin() < z && z < SectorBoundary::S0_zmax() && x > SectorBoundary::S0_xmin() && x < SectorBoundary::S0_xmax() && SectorBoundary::S0_ymin() < y && y < SectorBoundary::S0_ymax())
		    {
		      h_sector_number_matched->Fill(2);
		      crv_coinc_PEs_R1_mix2bb->Fill(PEs);
		      crv_coinc_angle_R1_mix2bb->Fill(angle);
		      crv_coinc_PEs_vs_angle_R1_mix2bb->Fill(PEs,angle);
		    }
		  else if (SectorBoundary::S1_zmin() < z && z < SectorBoundary::S1_zmax() && x > SectorBoundary::S1_xmin() && x < SectorBoundary::S1_xmax() && SectorBoundary::S1_ymin() < y && y < SectorBoundary::S1_ymax())
		    {
		      h_sector_number_matched->Fill(3);
		      crv_coinc_PEs_R2_mix2bb->Fill(PEs);
		      crv_coinc_angle_R2_mix2bb->Fill(angle);
		      crv_coinc_PEs_vs_angle_R2_mix2bb->Fill(PEs,angle);
		    }
		  else if (SectorBoundary::S2_zmin() < z && z < SectorBoundary::S2_zmax() && x > SectorBoundary::S2_xmin() && x < SectorBoundary::S2_xmax() && SectorBoundary::S2_ymin() < y && y < SectorBoundary::S2_ymax())
		    {
		      h_sector_number_matched->Fill(4);
		      crv_coinc_PEs_R3_mix2bb->Fill(PEs);
		      crv_coinc_angle_R3_mix2bb->Fill(angle);
		      crv_coinc_PEs_vs_angle_R3_mix2bb->Fill(PEs,angle);
		    }
		  else if (SectorBoundary::S3_zmin() < z && z < SectorBoundary::S3_zmax() && x > SectorBoundary::S3_xmin() && x < SectorBoundary::S3_xmax() && SectorBoundary::S3_ymin() < y && y < SectorBoundary::S3_ymax())
		    {
		      h_sector_number_matched->Fill(5);
		      crv_coinc_PEs_R4_mix2bb->Fill(PEs);
			  crv_coinc_angle_R4_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_R4_mix2bb->Fill(PEs,angle);
		    }
		  else if (SectorBoundary::S4_zmin() < z && z < SectorBoundary::S4_zmax() && x > SectorBoundary::S4_xmin() && x < SectorBoundary::S4_xmax() && SectorBoundary::S4_ymin() < y && y < SectorBoundary::S4_ymax())
		    {
		      h_sector_number_matched->Fill(6);
		      crv_coinc_PEs_R5_mix2bb->Fill(PEs);
		      crv_coinc_angle_R5_mix2bb->Fill(angle);
		      crv_coinc_PEs_vs_angle_R5_mix2bb->Fill(PEs,angle);
		    }
		  else if (SectorBoundary::S5_zmin() < z && z < SectorBoundary::S5_zmax() && x > SectorBoundary::S5_xmin() && x < SectorBoundary::S5_xmax() && SectorBoundary::S5_ymin() < y && y < SectorBoundary::S5_ymax())
		    {
		      h_sector_number_matched->Fill(8);
		      crv_coinc_PEs_R6_mix2bb->Fill(PEs);
		      crv_coinc_angle_R6_mix2bb->Fill(angle);
		      crv_coinc_PEs_vs_angle_R6_mix2bb->Fill(PEs,angle);
		    }
		}
		}
	    }
	  else if (crvcoinc.sectorType == 2)
	    {
	      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
		{
		  if (considerEvent== true && passCRV == false)
		    {
		      crv_coinc_angle_L_mix2bb->Fill(crvcoinc.angle);
		      crv_coinc_PEs_L_mix2bb->Fill(crvcoinc.PEs);
		      crv_coinc_nHits_L_mix2bb->Fill(crvcoinc.nHits);
		      crv_coinc_deltaT_L_mix2bb->Fill(crvcoinc.time - trkfit_time);
		      crv_PEs_per_hit_L_mix2bb->Fill(crvcoinc.PEs/crvcoinc.nHits);
		    }
		  
		  if (considerEvent == true && passCRV == false)
		    {
		      
		      if (SectorBoundary::S6_zmin() < z && z < SectorBoundary::S6_zmax() && x > SectorBoundary::S6_xmin() && x < SectorBoundary::S6_xmax() && SectorBoundary::S6_ymin() < y && y < SectorBoundary::S6_ymax())
			{
			  h_sector_number_matched->Fill(9);
			  crv_coinc_PEs_L1_mix2bb->Fill(PEs);
			  crv_coinc_angle_L1_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_L1_mix2bb->Fill(PEs,angle);
			}
		      else if (SectorBoundary::S7_zmin() < z && z < SectorBoundary::S7_zmax() && x > SectorBoundary::S7_xmin() && x < SectorBoundary::S7_xmax() && SectorBoundary::S7_ymin() < y && y < SectorBoundary::S7_ymax())
			{
			  h_sector_number_matched->Fill(10);
			  crv_coinc_PEs_L2_mix2bb->Fill(PEs);
			  crv_coinc_angle_L2_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_L2_mix2bb->Fill(PEs,angle);
			}
		      else if (SectorBoundary::S8_zmin() < z && z < SectorBoundary::S8_zmax() && x > SectorBoundary::S8_xmin() && x < SectorBoundary::S8_xmax() && SectorBoundary::S8_ymin() < y && y < SectorBoundary::S8_ymax())
			{
			  h_sector_number_matched->Fill(11);
			  crv_coinc_PEs_L3_mix2bb->Fill(PEs);
			  crv_coinc_angle_L3_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_L3_mix2bb->Fill(PEs,angle);
			}
		    }
		}
	      
	    }
	  else if (crvcoinc.sectorType == 5)
	    {
	      if (SectorBoundary::S16_zmin() < z && z < SectorBoundary::S16_zmax() && x > SectorBoundary::S16_xmin() && x <SectorBoundary::S16_xmax() && SectorBoundary::S16_ymin() < y && y < SectorBoundary::S16_ymax())
		{
		  h_sector_number_matched->Fill(18);
		  
	      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
		{
		  if (considerEvent== true && passCRV == false)
		    {
		      crv_coinc_angle_U_mix2bb->Fill(crvcoinc.angle);
		      crv_coinc_PEs_U_mix2bb->Fill(crvcoinc.PEs);
		      crv_coinc_nHits_U_mix2bb->Fill(crvcoinc.nHits);
		      crv_coinc_deltaT_U_mix2bb->Fill(crvcoinc.time - trkfit_time);
		      crv_PEs_per_hit_U_mix2bb->Fill(crvcoinc.PEs/crvcoinc.nHits);
		    }
		  
		  if (considerEvent== true && passCRV == false)
		    {
		      crv_coinc_PEs_U1_mix2bb->Fill(PEs);
		      crv_coinc_angle_U1_mix2bb->Fill(angle);
		      crv_coinc_PEs_vs_angle_U1_mix2bb->Fill(PEs,angle);
		      
		    }
		}
		}
	    }
	  else if (crvcoinc.sectorType == 6)
	    {
	      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
		{
		  if (considerEvent== true && passCRV == false)
		    {
		      crv_coinc_angle_D_mix2bb->Fill(crvcoinc.angle);
		      crv_coinc_PEs_D_mix2bb->Fill(crvcoinc.PEs);
		      crv_coinc_nHits_D_mix2bb->Fill(crvcoinc.nHits);
		      crv_coinc_deltaT_D_mix2bb->Fill(crvcoinc.time - trkfit_time);
		      crv_PEs_per_hit_D_mix2bb->Fill(crvcoinc.PEs/crvcoinc.nHits);
		    }
		  
		  if (considerEvent== true && passCRV == false)
		    {
		      if (SectorBoundary::S17_zmin() < z && z < SectorBoundary::S17_zmax() && x > SectorBoundary::S17_xmin() && x < SectorBoundary::S17_xmax() && SectorBoundary::S17_ymin() < y && y < SectorBoundary::S17_ymax())
			{
			  h_sector_number_matched->Fill(19);
			  crv_coinc_PEs_D1_mix2bb->Fill(PEs);
			  crv_coinc_angle_D1_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_D1_mix2bb->Fill(PEs,angle);
			}
		      else if (SectorBoundary::S18_zmin() < z && z < SectorBoundary::S18_zmax() && x > SectorBoundary::S18_xmin() && x < SectorBoundary::S18_xmax() && SectorBoundary::S18_ymin() < y && y < SectorBoundary::S18_ymax())
			{
			  h_sector_number_matched->Fill(20);
			  crv_coinc_PEs_D2_mix2bb->Fill(PEs);
			  crv_coinc_angle_D2_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_D2_mix2bb->Fill(PEs,angle);
			}
		      else if (SectorBoundary::S19_zmin() < z && z < SectorBoundary::S19_zmax() && x > SectorBoundary::S19_xmin() && x < SectorBoundary::S19_xmax() && SectorBoundary::S19_ymin() < y && y < SectorBoundary::S19_ymax())
			{
			  h_sector_number_matched->Fill(21);
			  crv_coinc_PEs_D3_mix2bb->Fill(PEs);
			  crv_coinc_angle_D3_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_D3_mix2bb->Fill(PEs,angle);
			}
		      
		      else if (SectorBoundary::S20_zmin() < z && z < SectorBoundary::S20_zmax() && x > SectorBoundary::S20_xmin() && x < SectorBoundary::S20_xmax() && SectorBoundary::S20_ymin() < y && y < SectorBoundary::S20_ymax())
			{
			  h_sector_number_matched->Fill(22);
			  crv_coinc_PEs_D4_mix2bb->Fill(PEs);
			  crv_coinc_angle_D4_mix2bb->Fill(angle);
			  crv_coinc_PEs_vs_angle_D4_mix2bb->Fill(PEs,angle);
			}
		    }
		}
	    }
	  else if (crvcoinc.sectorType == 9)
	    {
	      if ((PEsInSide0[0] > threshold || PEsInSide1[0] > threshold))
		{
		  if (considerEvent== true && passCRV == false)
		    {
		      
		      if (SectorBoundary::S21_zmin() < z && z < SectorBoundary::S21_zmax() && x > SectorBoundary::S21_xmin() && x < SectorBoundary::S21_xmax() && SectorBoundary::S21_ymin() < y && y < SectorBoundary::S21_ymax())
			{
			  h_sector_number_matched->Fill(23);
			  crv_coinc_PEs_vs_angle_C1_mix2bb->Fill(PEs,angle);
			  
			}
		      else if (SectorBoundary::S22_zmin() < z && z < SectorBoundary::S22_zmax() && x > SectorBoundary::S22_xmin() && x < SectorBoundary::S22_xmax() && SectorBoundary::S22_ymin() < y && y < SectorBoundary::S22_ymax())
			{
			  h_sector_number_matched->Fill(24);
			  crv_coinc_PEs_vs_angle_C2_mix2bb->Fill(PEs,angle);
			}
		      else if (SectorBoundary::S23_zmin() < z && z < SectorBoundary::S23_zmax() && x > SectorBoundary::S23_xmin() && x < SectorBoundary::S23_xmax() && SectorBoundary::S23_ymin() < y && y < SectorBoundary::S23_ymax())
			{
			  h_sector_number_matched->Fill(25);
			  crv_coinc_PEs_vs_angle_C3_mix2bb->Fill(PEs,angle);
			}
		      else if (SectorBoundary::S24_zmin() < z && z < SectorBoundary::S24_zmax() && x > SectorBoundary::S24_xmin() && x < SectorBoundary::S24_xmax() && SectorBoundary::S24_ymin() < y && y < SectorBoundary::S24_ymax())
			{
			  h_sector_number_matched->Fill(26);
			  crv_coinc_PEs_vs_angle_C4_mix2bb->Fill(PEs,angle);
			}
		      
		      crv_coinc_angle_C_mix2bb->Fill(crvcoinc.angle);
		      crv_coinc_PEs_C_mix2bb->Fill(crvcoinc.PEs);
		      crv_coinc_nHits_C_mix2bb->Fill(crvcoinc.nHits);
		      crv_coinc_deltaT_C_mix2bb->Fill(crvcoinc.time - trkfit_time);
		      crv_PEs_per_hit_C_mix2bb->Fill(crvcoinc.PEs/crvcoinc.nHits);
		    }
		}
	    }
	  
	}
    }
  }
 
  std::cout << "D" << std::endl;

  std::string filename_out = "crvVarDists_" + fileout;
  
  TFile *fout = new TFile(filename_out.c_str(),"RECREATE");

  crv_coinc_angle_T_cosmic->Write();
  crv_coinc_PEs_T_cosmic->Write();
  crv_coinc_nHits_T_cosmic->Write();
  crv_coinc_deltaT_T_cosmic->Write();
  crv_PEs_per_hit_T_cosmic->Write(); 
  
  crv_coinc_angle_T_mix2bb->Write();
  crv_coinc_PEs_T_mix2bb->Write();
  crv_coinc_nHits_T_mix2bb->Write();
  crv_coinc_deltaT_T_mix2bb->Write();
  crv_PEs_per_hit_T_mix2bb->Write();

  crv_coinc_angle_R_cosmic->Write();
  crv_coinc_PEs_R_cosmic->Write();
  crv_coinc_nHits_R_cosmic->Write();
  crv_coinc_deltaT_R_cosmic->Write();
  crv_PEs_per_hit_R_cosmic->Write();

  crv_coinc_angle_R_mix2bb->Write();
  crv_coinc_PEs_R_mix2bb->Write();
  crv_coinc_nHits_R_mix2bb->Write();
  crv_coinc_deltaT_R_mix2bb->Write();
  crv_PEs_per_hit_R_mix2bb->Write();


    crv_coinc_angle_L_cosmic->Write();
  crv_coinc_PEs_L_cosmic->Write();
  crv_coinc_nHits_L_cosmic->Write();
  crv_coinc_deltaT_L_cosmic->Write();
  crv_PEs_per_hit_L_cosmic->Write();

  crv_coinc_angle_L_mix2bb->Write();
  crv_coinc_PEs_L_mix2bb->Write();
  crv_coinc_nHits_L_mix2bb->Write();
  crv_coinc_deltaT_L_mix2bb->Write();
 crv_PEs_per_hit_L_mix2bb->Write();


  crv_coinc_angle_U_cosmic->Write();
  crv_coinc_PEs_U_cosmic->Write();
  crv_coinc_nHits_U_cosmic->Write();
  crv_coinc_deltaT_U_cosmic->Write();
  crv_PEs_per_hit_U_cosmic->Write();

  crv_coinc_angle_U_mix2bb->Write();
  crv_coinc_PEs_U_mix2bb->Write();
  crv_coinc_nHits_U_mix2bb->Write();
  crv_coinc_deltaT_U_mix2bb->Write();
  crv_PEs_per_hit_U_mix2bb->Write();


  crv_coinc_angle_D_cosmic->Write();
  crv_coinc_PEs_D_cosmic->Write();
  crv_coinc_nHits_D_cosmic->Write();
  crv_coinc_deltaT_D_cosmic->Write();
  crv_PEs_per_hit_D_cosmic->Write();

  crv_coinc_angle_D_mix2bb->Write();
  crv_coinc_PEs_D_mix2bb->Write();
  crv_coinc_nHits_D_mix2bb->Write();
  crv_coinc_deltaT_D_mix2bb->Write();
  crv_PEs_per_hit_D_mix2bb->Write();


  crv_coinc_angle_C_cosmic->Write();
  crv_coinc_PEs_C_cosmic->Write();
  crv_coinc_nHits_C_cosmic->Write();
  crv_coinc_deltaT_C_cosmic->Write();
  crv_PEs_per_hit_C_cosmic->Write();

  crv_coinc_angle_C_mix2bb->Write();
  crv_coinc_PEs_C_mix2bb->Write();
  crv_coinc_nHits_C_mix2bb->Write();
  crv_coinc_deltaT_C_mix2bb->Write();
  crv_PEs_per_hit_C_mix2bb->Write();
  
   crv_coinc_angle_Ext_cosmic->Write();
  crv_coinc_PEs_Ext_cosmic->Write();
  crv_coinc_nHits_Ext_cosmic->Write();
  crv_coinc_deltaT_Ext_cosmic->Write();
  crv_PEs_per_hit_Ext_cosmic->Write();

  
  crv_coinc_angle_Ext_mix2bb->Write();
  crv_coinc_PEs_Ext_mix2bb->Write();
  crv_coinc_PEs_Ext_mix2bb_wide->Write();
  crv_coinc_nHits_Ext_mix2bb->Write();
  crv_coinc_deltaT_Ext_mix2bb->Write();
  crv_PEs_per_hit_Ext_mix2bb->Write();

  // SU2020b


  /*
  // evenly distribute unvetoed events (including TS hole muons)
  float ineffR1 = 0.029;
  float ineffR2 = 0.00009;
  float ineffR3 = 0.0483;
  float ineffR4 = 0.0334;
  float ineffR5 = 0.00414;
  float ineffR6 = 0.03954;
  
  float ineffT1 = 0.0207;
  float ineffT2 = 0.0087;
  float ineffT3 = 0.000047;
  float ineffT4 = 0.000064;
  float ineffT5 = 0.043;


  float ineffL1 = 0.002288;
  float ineffL2 = 0.0063;
  float ineffL3 = 0.217;
  
  float ineffE1 = 0.217;
  float ineffE2 = 0.189;
  
  float ineffU1 = 0.435;
  float ineffD1 = 0.1;
  float ineffD2 = 0.1;
  float ineffD3 = 0.1;
  float ineffD4 = 0.1;
  
  float ineffC3 = 0.435;
  float ineffC4 = 0.1;
  */

  
  // using hierarchical model
  float ineffR1 = 0.00047;                                                                                      
  float ineffR2 = 0.00035;                                                                                    
  float ineffR3 = 0.00044;                                                                                     
  float ineffR4 = 0.000462;                                                                                     
  float ineffR5 = 0.000448;                                                                                    
  float ineffR6 = 0.0004545;                                                                                    
                                                                                                              
  float ineffT1 = 0.000476;                                                                                     
  float ineffT2 = 0.00048;                                                                                     
  float ineffT3 = 0.00038;                                                                                   
  float ineffT4 = 0.0008;                                                                                   
  float ineffT5 = 0.005;                                                                                      
                                                                                                              
                                                                                                              
  float ineffL1 = 0.000432;                                                                                   
  float ineffL2 = 0.000464;                                                                                     
  float ineffL3 = 0.0005;                                                                                      
                                                                                                              
  float ineffE1 = 0.0025;                                                                                      
  float ineffE2 = 0.000435;                                                                                      
                                                                                                              
  float ineffU1 = 0.0005;                                                                                      
  float ineffD1 = 0.1;                                                                                        
  float ineffD2 = 0.1;                                                                                        
  float ineffD3 = 0.1;                                                                                        
  float ineffD4 = 0.1;                                                                                        
                                                                                                              
  float ineffC3 = 0.0005;                                                                                      
  float ineffC4 = 0.1;

  
  /*
   // Jeffreys prior answer
float ineffR1 = 0.03;
  float ineffR2 = 0.0001;
  float ineffR3 = 0.0478;
  float ineffR4 = 0.0346;
  float ineffR5 = 0.00476;
  float ineffR6 = 0.04;

  float ineffT1 = 0.0219;
  float ineffT2 = 0.0098;
  float ineffT3 = 0.000376;
  float ineffT4 = 0.000803;
  float ineffT5 = 0.043;


  float ineffL1 = 0.00263;
  float ineffL2 = 0.0071;
  float ineffL3 = 0.145;

  float ineffE1 = 0.215;
  float ineffE2 = 0.126;


  float ineffU1 = 0.2;
  float ineffD1 = 0.1;
  float ineffD2 = 0.1;
  float ineffD3 = 0.1;
  float ineffD4 = 0.1;

  float ineffC3 = 0.2;
  float ineffC4 = 0.1;
  


  */


  // total number background events
  //float mix2bb_R1_total = n_events->Integral();
  //float mix2bb_R1_pass = crv_coinc_PEs_vs_angle_R1_mix2bb->Integral(crv_coinc_PEs_R1_cosmic->FindFirstBinAbove(0),400,crv_coinc_angle_R1_cosmic->FindFirstBinAbove(0), crv_coinc_angle_R1_cosmic->FindLastBinAbove(0));
  //float mix2bb_R1_fraction_fail = (mix2bb_R1_total - mix2bb_R1_pass)/mix2bb_R1_total;

  //std::cout << "mix2bb_R1_fraction_fail = " << mix2bb_R1_fraction_fail << std::endl;

  
  float minSlope_R1 = (crv_coinc_angle_R1_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_R1 = (crv_coinc_angle_R1_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_R1 = " << minSlope_R1 << std::endl;
  std::cout << "maxSlope_R1 = " << maxSlope_R1 << std::endl;

  float minSlope_R2 = (crv_coinc_angle_R2_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_R2 = (crv_coinc_angle_R2_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_R2 = " << minSlope_R2 << std::endl;
  std::cout << "maxSlope_R2 = " << maxSlope_R2 << std::endl;

  float minSlope_R3 = (crv_coinc_angle_R3_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_R3 = (crv_coinc_angle_R3_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_R3 = " << minSlope_R3 << std::endl;
  std::cout << "maxSlope_R3 = " << maxSlope_R3 << std::endl;

  float minSlope_R4 = (crv_coinc_angle_R4_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_R4 = (crv_coinc_angle_R4_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_R4 = " << minSlope_R4 << std::endl;
  std::cout << "maxSlope_R4 = " << maxSlope_R4 << std::endl;

  
  float minSlope_R5 = (crv_coinc_angle_R5_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_R5 = (crv_coinc_angle_R5_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_R5 = " << minSlope_R5 << std::endl;
  std::cout << "maxSlope_R5 = " << maxSlope_R5 << std::endl;

  float minSlope_R6 = (crv_coinc_angle_R6_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_R6 = (crv_coinc_angle_R6_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_R6 = " << minSlope_R6 << std::endl;
  std::cout << "maxSlope_R6 = " << maxSlope_R6 << std::endl;

  float minSlope_L1 = (crv_coinc_angle_L1_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_L1 = (crv_coinc_angle_L1_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_L1 = " << minSlope_L1 << std::endl;
  std::cout << "maxSlope_L1 = " << maxSlope_L1 << std::endl;

  float minSlope_L2 = (crv_coinc_angle_L2_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_L2 = (crv_coinc_angle_L2_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_L2 = " << minSlope_L2 << std::endl;
  std::cout << "maxSlope_L2 = " << maxSlope_L2 << std::endl;

  float minSlope_L3 = (crv_coinc_angle_L3_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_L3 = (crv_coinc_angle_L3_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_L3 = " << minSlope_L3 << std::endl;
  std::cout << "maxSlope_L3 = " << maxSlope_L3 << std::endl;

  float minSlope_T1 = (crv_coinc_angle_T1_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_T1 = (crv_coinc_angle_T1_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_T1 = " << minSlope_T1 << std::endl;
  std::cout << "maxSlope_T1 = " << maxSlope_T1 << std::endl;

  float minSlope_T2 = (crv_coinc_angle_T2_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_T2 = (crv_coinc_angle_T2_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_T2 = " << minSlope_T2 << std::endl;
  std::cout << "maxSlope_T2 = " << maxSlope_T2 << std::endl;

  float minSlope_T3 = (crv_coinc_angle_T3_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_T3 = (crv_coinc_angle_T3_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_T3 = " << minSlope_T3 << std::endl;
  std::cout << "maxSlope_T3 = " << maxSlope_T3 << std::endl;


  float minSlope_T4 = (crv_coinc_angle_T4_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_T4 = (crv_coinc_angle_T4_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_T4 = " << minSlope_T4 << std::endl;
  std::cout << "maxSlope_T4 = " << maxSlope_T4 << std::endl;

  float minSlope_T5 = (crv_coinc_angle_T5_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_T5 = (crv_coinc_angle_T5_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_T5 = " << minSlope_T5 << std::endl;
  std::cout << "maxSlope_T5 = " << maxSlope_T5 << std::endl;

  float minSlope_E1 = (crv_coinc_angle_E1_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_E1 = (crv_coinc_angle_E1_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_E1 = " << minSlope_E1 << std::endl;
  std::cout << "maxSlope_E1 = " << maxSlope_E1 << std::endl;

  float minSlope_E2 = (crv_coinc_angle_E2_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_E2 = (crv_coinc_angle_E2_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_E2 = " << minSlope_E2 << std::endl;
  std::cout << "maxSlope_E2 = " << maxSlope_E2 << std::endl;

  float minSlope_U1 = (crv_coinc_angle_U1_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_U1 = (crv_coinc_angle_U1_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_U1 = " << minSlope_U1 << std::endl;
  std::cout << "maxSlope_U1 = " << maxSlope_U1 << std::endl;

  float minSlope_D1 = (crv_coinc_angle_D1_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_D1 = (crv_coinc_angle_D1_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_D1 = " << minSlope_D1 << std::endl;
  std::cout << "maxSlope_D1 = " << maxSlope_D1 << std::endl;

  float minSlope_D2 = (crv_coinc_angle_D2_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_D2 = (crv_coinc_angle_D2_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_D2 = " << minSlope_D2 << std::endl;
  std::cout << "maxSlope_D2 = " << maxSlope_D2 << std::endl;

  float minSlope_D3 = (crv_coinc_angle_D3_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_D3 = (crv_coinc_angle_D3_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_D3 = " << minSlope_D3 << std::endl;
  std::cout << "maxSlope_D3 = " << maxSlope_D3 << std::endl;

  float minSlope_D4 = (crv_coinc_angle_D4_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_D4 = (crv_coinc_angle_D4_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_D4 = " << minSlope_D4 << std::endl;
  std::cout << "maxSlope_D4 = " << maxSlope_D4 << std::endl;
  
  float minSlope_C3 = (crv_coinc_angle_C3_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_C3 = (crv_coinc_angle_C3_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_C3 = " << minSlope_C3 << std::endl;
  std::cout << "maxSlope_C3 = " << maxSlope_C3 << std::endl;

  float minSlope_C4 = (crv_coinc_angle_C4_cosmic->FindFirstBinAbove(0)-1)*0.05 + -10;
  float maxSlope_C4 = (crv_coinc_angle_C4_cosmic->FindLastBinAbove(0))*0.05 + -10;

  std::cout << "minSlope_C4 = " << minSlope_C4 << std::endl;
  std::cout << "maxSlope_C4 = " << maxSlope_C4 << std::endl;




  float total_T1 = crv_coinc_PEs_T1_cosmic->Integral();
  float min_cut_T1_PEs = 0;
  float total_T1_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)
      float tail = crv_coinc_PEs_T1_cosmic->Integral(i, -1); // -1 = last bin
      
      if (tail < (1-ineffT1) * total_T1)  // e.g. efficiency = 0.95
	{
	  min_cut_T1_PEs = crv_coinc_PEs_T1_cosmic->GetBinLowEdge(i);
	  total_T1_mix2bb = crv_coinc_PEs_T1_mix2bb->Integral(0,i);
	  break;
	}
    }

  float total_T2 = crv_coinc_PEs_T2_cosmic->Integral();
  float min_cut_T2_PEs = 0;
  float total_T2_mix2bb = 0;

  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_T2_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffT2) * total_T2)  // e.g. efficiency = 0.95                                            
        {
          min_cut_T2_PEs = crv_coinc_PEs_T2_cosmic->GetBinLowEdge(i);
	  total_T2_mix2bb = crv_coinc_PEs_T2_mix2bb->Integral(0,i);
          break;
        }
    }


  float total_T3 = crv_coinc_PEs_T3_cosmic->Integral();
  float min_cut_T3_PEs = 0;
  float total_T3_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_T3_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffT3) * total_T3)  // e.g. efficiency = 0.95                                            
        {
          min_cut_T3_PEs = crv_coinc_PEs_T3_cosmic->GetBinLowEdge(i);
	  total_T3_mix2bb = crv_coinc_PEs_T3_mix2bb->Integral(0,i);
	  break;
        }
    }

  float total_T4 = crv_coinc_PEs_T4_cosmic->Integral();
  float min_cut_T4_PEs = 0;
  float total_T4_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_T4_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffT4) * total_T4)  // e.g. efficiency = 0.95                                            
        {
          min_cut_T4_PEs = crv_coinc_PEs_T4_cosmic->GetBinLowEdge(i);
	  total_T4_mix2bb = crv_coinc_PEs_T4_mix2bb->Integral(0,i);
	  break;
        }
    }


  float total_T5 = crv_coinc_PEs_T5_cosmic->Integral();
  float min_cut_T5_PEs = 0;
  float total_T5_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_T5_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffT5) * total_T5)  // e.g. efficiency = 0.95                                            
        {
          min_cut_T5_PEs = crv_coinc_PEs_T5_cosmic->GetBinLowEdge(i);
	  total_T5_mix2bb = crv_coinc_PEs_T5_mix2bb->Integral(0,i);
	  break;
        }
    }


  float total_R1 = crv_coinc_PEs_R1_cosmic->Integral();
  float min_cut_R1_PEs = 0;
  float total_R1_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_R1_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffR1) * total_R1)  // e.g. efficiency = 0.95                                            
        {
          min_cut_R1_PEs = crv_coinc_PEs_R1_cosmic->GetBinLowEdge(i);
	  total_R1_mix2bb = crv_coinc_PEs_R1_mix2bb->Integral(0,i);
	  break;
        }
    }

  float total_R2 = crv_coinc_PEs_R2_cosmic->Integral();
  float min_cut_R2_PEs = 0;
  float total_R2_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_R2_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffR2) * total_R2)  // e.g. efficiency = 0.95                                            
        {
          min_cut_R2_PEs = crv_coinc_PEs_R2_cosmic->GetBinLowEdge(i);
	  total_R2_mix2bb = crv_coinc_PEs_R2_mix2bb->Integral(0,i);
	  break;
        }
    }

  float total_R3 = crv_coinc_PEs_R3_cosmic->Integral();
  float min_cut_R3_PEs = 0;
  float total_R3_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_R3_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffR3) * total_R3)  // e.g. efficiency = 0.95                                            
        {
          min_cut_R3_PEs = crv_coinc_PEs_R3_cosmic->GetBinLowEdge(i);
	  total_R3_mix2bb = crv_coinc_PEs_R3_mix2bb->Integral(0,i);
	  break;
        }
    }


  float total_R4 = crv_coinc_PEs_R4_cosmic->Integral();
  float min_cut_R4_PEs = 0;
  float total_R4_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_R4_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffR4) * total_R4)  // e.g. efficiency = 0.95                                            
        {
          min_cut_R4_PEs = crv_coinc_PEs_R4_cosmic->GetBinLowEdge(i);
	  total_R4_mix2bb = crv_coinc_PEs_R4_mix2bb->Integral(0,i);
	  break;
        }
    }

  float total_R5 = crv_coinc_PEs_R5_cosmic->Integral();
  float min_cut_R5_PEs = 0;
  float total_R5_mix2bb = 0;

  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_R5_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffR5) * total_R5)  // e.g. efficiency = 0.95                                            
        {
          min_cut_R5_PEs = crv_coinc_PEs_R5_cosmic->GetBinLowEdge(i);
	  total_R5_mix2bb = crv_coinc_PEs_R5_mix2bb->Integral(0,i);
	  break;
        }
    }


  float total_R6 = crv_coinc_PEs_R6_cosmic->Integral();
  float min_cut_R6_PEs = 0;
  float total_R6_mix2bb = 0;

  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_R6_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffR6) * total_R6)  // e.g. efficiency = 0.95                                            
        {
          min_cut_R6_PEs = crv_coinc_PEs_R6_cosmic->GetBinLowEdge(i);
	  total_R6_mix2bb = crv_coinc_PEs_R6_mix2bb->Integral(0,i);
	  break;
        }
    }

  float total_L1 = crv_coinc_PEs_L1_cosmic->Integral();
  float min_cut_L1_PEs = 0;
  float total_L1_mix2bb = 0;

  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_L1_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffL1) * total_L1)  // e.g. efficiency = 0.95                                            
        {
          min_cut_L1_PEs = crv_coinc_PEs_L1_cosmic->GetBinLowEdge(i);
	  total_L1_mix2bb = crv_coinc_PEs_L1_mix2bb->Integral(0,i);
	  break;
        }
    }


  float total_L2 = crv_coinc_PEs_L2_cosmic->Integral();
  float min_cut_L2_PEs = 0;
  float total_L2_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_L2_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffL2) * total_L2)  // e.g. efficiency = 0.95                                            
        {
          min_cut_L2_PEs = crv_coinc_PEs_L2_cosmic->GetBinLowEdge(i);
	  total_L2_mix2bb = crv_coinc_PEs_L2_mix2bb->Integral(0,i);
	  break;
        }
    }


  float total_L3 = crv_coinc_PEs_L3_cosmic->Integral();
  float min_cut_L3_PEs = 0;
  float total_L3_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_L3_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffL3) * total_L3)  // e.g. efficiency = 0.95                                            
        {
          min_cut_L3_PEs = crv_coinc_PEs_L3_cosmic->GetBinLowEdge(i);
	  total_L3_mix2bb = crv_coinc_PEs_L3_mix2bb->Integral(0,i);
	  break;
        }
    }

  float total_E1 = crv_coinc_PEs_E1_cosmic->Integral();
  float min_cut_E1_PEs = 0;
  float total_E1_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                        
      float tail = crv_coinc_PEs_E1_cosmic->Integral(i, -1); // -1 = last bin                                 
	
      if (tail < (1-ineffE1) * total_E1)  // e.g. efficiency = 0.95                                            
        {
          min_cut_E1_PEs = crv_coinc_PEs_E1_cosmic->GetBinLowEdge(i);
	  total_E1_mix2bb = crv_coinc_PEs_E1_mix2bb->Integral(0,i);
	  break;
        }
    }


  float total_E2 = crv_coinc_PEs_E2_cosmic->Integral();
  float min_cut_E2_PEs = 0;
  float total_E2_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                       \
                                                                                                              
      float tail = crv_coinc_PEs_E2_cosmic->Integral(i, -1); // -1 = last bin                                \
                                                                                                              

      if (tail < (1-ineffE2) * total_E2)  // e.g. efficiency = 0.95                                           \
                                                                                                              
        {
          min_cut_E2_PEs = crv_coinc_PEs_E2_cosmic->GetBinLowEdge(i);
	  total_E2_mix2bb = crv_coinc_PEs_E2_mix2bb->Integral(0,i);
	  break;
        }
    }


  float total_U1 = crv_coinc_PEs_U1_cosmic->Integral();
  float min_cut_U1_PEs = 0;
  float total_U1_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                       \
                                                                                                              
      float tail = crv_coinc_PEs_U1_cosmic->Integral(i, -1); // -1 = last bin                                \
                                                                                                              

      if (tail < (1-ineffU1) * total_U1)  // e.g. efficiency = 0.95                                           \
                                                                                                              
        {
          min_cut_U1_PEs = crv_coinc_PEs_U1_cosmic->GetBinLowEdge(i);
	  total_U1_mix2bb = crv_coinc_PEs_U1_mix2bb->Integral(0,i);
	  break;
	  
        }
    }




  float total_C3 = crv_coinc_PEs_C3_cosmic->Integral();
  float min_cut_C3_PEs = 0;
  float total_C3_mix2bb = 0;
  
  for (int i = 0; i < 400; i++)
    {
      // Integral from bin i to the last bin (tail integral above cut)                                       \
                                                                                                              
      float tail = crv_coinc_PEs_C3_cosmic->Integral(i, -1); // -1 = last bin                                \
                                                                                                              

      if (tail < (1-ineffC3) * total_C3)  // e.g. efficiency = 0.95                                           \
                                                                                                              
        {
          min_cut_C3_PEs = crv_coinc_PEs_C3_cosmic->GetBinLowEdge(i);
	  total_C3_mix2bb = crv_coinc_PEs_C3_mix2bb->Integral(0,i);
	  break;
        }
    }

  std::cout << "min cut R1 PEs: " << min_cut_R1_PEs << std::endl;
  std::cout << "min cut R2 PEs: " << min_cut_R2_PEs << std::endl;
  std::cout << "min cut R3 PEs: " << min_cut_R3_PEs << std::endl;
  std::cout << "min cut R4 PEs: " << min_cut_R4_PEs << std::endl;
  std::cout << "min cut R5 PEs: " << min_cut_R5_PEs << std::endl;
  std::cout << "min cut R6 PEs: " << min_cut_R6_PEs << std::endl;
  std::cout << "min cut L1 PEs: " << min_cut_L1_PEs << std::endl;
  std::cout << "min cut L2 PEs: " << min_cut_L2_PEs << std::endl;
  std::cout << "min cut L3 PEs: " << min_cut_L3_PEs << std::endl;
  std::cout << "min cut T1 PEs: " << min_cut_T1_PEs << std::endl;
  std::cout << "min cut T2 PEs: " << min_cut_T2_PEs << std::endl;
  std::cout << "min cut T3 PEs: " << min_cut_T3_PEs << std::endl;
  std::cout << "min cut T4 PEs: " << min_cut_T4_PEs << std::endl;
  std::cout << "min cut T5 PEs: " << min_cut_T5_PEs << std::endl;
  std::cout << "min cut E1 PEs: " << min_cut_E1_PEs << std::endl;
  std::cout << "min cut E2 PEs: " << min_cut_E2_PEs << std::endl;
  std::cout << "min cut U1 PEs: " << min_cut_U1_PEs << std::endl;
  std::cout << "min cut C3 PEs: " << min_cut_C3_PEs << std::endl;


  
  
  std::cout << "num events Mix2bb sector R1 = " << crv_coinc_PEs_R1_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector R2 = " << crv_coinc_PEs_R2_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector R3 = " << crv_coinc_PEs_R3_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector R4 = " << crv_coinc_PEs_R4_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector R5 = " << crv_coinc_PEs_R5_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector R6 = " << crv_coinc_PEs_R6_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector L1 = " << crv_coinc_PEs_L1_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector L2 = " << crv_coinc_PEs_L2_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector L3 = " << crv_coinc_PEs_L3_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector T1 = " << crv_coinc_PEs_T1_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector T2 = " << crv_coinc_PEs_T2_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector T3 = " << crv_coinc_PEs_T3_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector T4 = " << crv_coinc_PEs_T4_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector T5 = " << crv_coinc_PEs_T5_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector E1 = " << crv_coinc_PEs_E1_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector E2 = " << crv_coinc_PEs_E2_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector U1 = " << crv_coinc_PEs_U1_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector D1 = " << crv_coinc_PEs_D1_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector D2 = " << crv_coinc_PEs_D2_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector D3 = " << crv_coinc_PEs_D3_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector D4 = " << crv_coinc_PEs_D4_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector C1 = " << crv_coinc_PEs_C1_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector C2 = " << crv_coinc_PEs_C2_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector C3 = " << crv_coinc_PEs_C3_mix2bb->Integral() << std::endl;
  std::cout << "num events Mix2bb sector C4 = " << crv_coinc_PEs_C4_mix2bb->Integral() << std::endl;
  
  std::cout << "frac mix2bb R1 PEs: " << total_R1_mix2bb/crv_coinc_PEs_R1_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb R2 PEs: " << total_R2_mix2bb/crv_coinc_PEs_R2_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb R3 PEs: " << total_R3_mix2bb/crv_coinc_PEs_R3_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb R4 PEs: " << total_R4_mix2bb/crv_coinc_PEs_R4_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb R5 PEs: " << total_R5_mix2bb/crv_coinc_PEs_R5_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb R6 PEs: " << total_R6_mix2bb/crv_coinc_PEs_R6_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb L1 PEs: " << total_L1_mix2bb/crv_coinc_PEs_L1_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb L2 PEs: " << total_L2_mix2bb/crv_coinc_PEs_L2_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb L3 PEs: " << total_L3_mix2bb/crv_coinc_PEs_L3_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb T1 PEs: " << total_T1_mix2bb/crv_coinc_PEs_T1_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb T2 PEs: " << total_T2_mix2bb/crv_coinc_PEs_T2_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb T3 PEs: " << total_T3_mix2bb/crv_coinc_PEs_T3_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb T4 PEs: " << total_T4_mix2bb/crv_coinc_PEs_T4_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb T5 PEs: " << total_T5_mix2bb/crv_coinc_PEs_T5_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb E1 PEs: " << total_E1_mix2bb/crv_coinc_PEs_E1_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb E2 PEs: " << total_E2_mix2bb/crv_coinc_PEs_E2_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb U1 PEs: " << total_U1_mix2bb/crv_coinc_PEs_U1_mix2bb->Integral() << std::endl;
  std::cout << "frac mix2bb C3 PEs: " << total_C3_mix2bb/crv_coinc_PEs_C3_mix2bb->Integral() << std::endl;
  
  crv_coinc_PEs_vs_angle_R1_mix2bb->Write();
  crv_coinc_PEs_vs_angle_R2_mix2bb->Write();
  crv_coinc_PEs_vs_angle_R3_mix2bb->Write();
  crv_coinc_PEs_vs_angle_R4_mix2bb->Write();
  crv_coinc_PEs_vs_angle_R5_mix2bb->Write();
  crv_coinc_PEs_vs_angle_R6_mix2bb->Write();
  crv_coinc_PEs_vs_angle_L1_mix2bb->Write();
  crv_coinc_PEs_vs_angle_L2_mix2bb->Write();
  crv_coinc_PEs_vs_angle_L3_mix2bb->Write();
  crv_coinc_PEs_vs_angle_T1_mix2bb->Write();
  crv_coinc_PEs_vs_angle_T2_mix2bb->Write();
  crv_coinc_PEs_vs_angle_T3_mix2bb->Write();
  crv_coinc_PEs_vs_angle_T4_mix2bb->Write();
  crv_coinc_PEs_vs_angle_T5_mix2bb->Write();
  crv_coinc_PEs_vs_angle_E1_mix2bb->Write();
  crv_coinc_PEs_vs_angle_E2_mix2bb->Write();
  crv_coinc_PEs_vs_angle_U1_mix2bb->Write();
  crv_coinc_PEs_vs_angle_D1_mix2bb->Write();
  crv_coinc_PEs_vs_angle_D2_mix2bb->Write();
  crv_coinc_PEs_vs_angle_D3_mix2bb->Write();
  crv_coinc_PEs_vs_angle_D4_mix2bb->Write();
  crv_coinc_PEs_vs_angle_C1_mix2bb->Write();
  crv_coinc_PEs_vs_angle_C2_mix2bb->Write();
  crv_coinc_PEs_vs_angle_C3_mix2bb->Write();
  crv_coinc_PEs_vs_angle_C4_mix2bb->Write();
  
  crv_coinc_PEs_R1_cosmic->Write();
  crv_coinc_PEs_R2_cosmic->Write();
  crv_coinc_PEs_R3_cosmic->Write();
  crv_coinc_PEs_R4_cosmic->Write();
  crv_coinc_PEs_R5_cosmic->Write();
  crv_coinc_PEs_R6_cosmic->Write();
  crv_coinc_PEs_L1_cosmic->Write();
  crv_coinc_PEs_L2_cosmic->Write();
  crv_coinc_PEs_L3_cosmic->Write();
  crv_coinc_PEs_T1_cosmic->Write();
  crv_coinc_PEs_T2_cosmic->Write();
  crv_coinc_PEs_T3_cosmic->Write();
  crv_coinc_PEs_T4_cosmic->Write();
  crv_coinc_PEs_T5_cosmic->Write();
  crv_coinc_PEs_E1_cosmic->Write();
  crv_coinc_PEs_E2_cosmic->Write();
  crv_coinc_PEs_U1_cosmic->Write();
  crv_coinc_PEs_D1_cosmic->Write();
  crv_coinc_PEs_D2_cosmic->Write();
  crv_coinc_PEs_D3_cosmic->Write();
  crv_coinc_PEs_D4_cosmic->Write();
  crv_coinc_PEs_C1_cosmic->Write();
  crv_coinc_PEs_C2_cosmic->Write();
  crv_coinc_PEs_C3_cosmic->Write();
  crv_coinc_PEs_C4_cosmic->Write();
						

  crv_coinc_PEs_R1_mix2bb->Write();
  crv_coinc_PEs_R2_mix2bb->Write();
  crv_coinc_PEs_R3_mix2bb->Write();
  crv_coinc_PEs_R4_mix2bb->Write();
  crv_coinc_PEs_R5_mix2bb->Write();
  crv_coinc_PEs_R6_mix2bb->Write();
  crv_coinc_PEs_L1_mix2bb->Write();
  crv_coinc_PEs_L2_mix2bb->Write();
  crv_coinc_PEs_L3_mix2bb->Write();
  crv_coinc_PEs_T1_mix2bb->Write();
  crv_coinc_PEs_T2_mix2bb->Write();
  crv_coinc_PEs_T3_mix2bb->Write();
  crv_coinc_PEs_T4_mix2bb->Write();
  crv_coinc_PEs_T5_mix2bb->Write();
  crv_coinc_PEs_E1_mix2bb->Write();
  crv_coinc_PEs_E1_mix2bb_wide->Write();
  crv_coinc_PEs_E2_mix2bb->Write();
  crv_coinc_PEs_E2_mix2bb_wide->Write();
  crv_coinc_PEs_U1_mix2bb->Write();
  crv_coinc_PEs_D1_mix2bb->Write();
  crv_coinc_PEs_D2_mix2bb->Write();
  crv_coinc_PEs_D3_mix2bb->Write();
  crv_coinc_PEs_D4_mix2bb->Write();
  crv_coinc_PEs_C1_mix2bb->Write();
  crv_coinc_PEs_C2_mix2bb->Write();
  crv_coinc_PEs_C3_mix2bb->Write();
  crv_coinc_PEs_C4_mix2bb->Write();


  crv_coinc_angle_R1_cosmic->Write();
  crv_coinc_angle_R2_cosmic->Write();
  crv_coinc_angle_R3_cosmic->Write();
  crv_coinc_angle_R4_cosmic->Write();
  crv_coinc_angle_R5_cosmic->Write();
  crv_coinc_angle_R6_cosmic->Write();
  crv_coinc_angle_L1_cosmic->Write();
  crv_coinc_angle_L2_cosmic->Write();
  crv_coinc_angle_L3_cosmic->Write();
  crv_coinc_angle_T1_cosmic->Write();
  crv_coinc_angle_T2_cosmic->Write();
  crv_coinc_angle_T3_cosmic->Write();
  crv_coinc_angle_T4_cosmic->Write();
  crv_coinc_angle_T5_cosmic->Write();
  crv_coinc_angle_E1_cosmic->Write();
  crv_coinc_angle_E2_cosmic->Write();
  crv_coinc_angle_U1_cosmic->Write();
  crv_coinc_angle_D1_cosmic->Write();
  crv_coinc_angle_D2_cosmic->Write();
  crv_coinc_angle_D3_cosmic->Write();
  crv_coinc_angle_D4_cosmic->Write();
  crv_coinc_angle_C1_cosmic->Write();
  crv_coinc_angle_C2_cosmic->Write();
  crv_coinc_angle_C3_cosmic->Write();
  crv_coinc_angle_C4_cosmic->Write();

    crv_coinc_angle_R1_mix2bb->Write();
  crv_coinc_angle_R2_mix2bb->Write();
  crv_coinc_angle_R3_mix2bb->Write();
  crv_coinc_angle_R4_mix2bb->Write();
  crv_coinc_angle_R5_mix2bb->Write();
  crv_coinc_angle_R6_mix2bb->Write();
  crv_coinc_angle_L1_mix2bb->Write();
  crv_coinc_angle_L2_mix2bb->Write();
  crv_coinc_angle_L3_mix2bb->Write();
  crv_coinc_angle_T1_mix2bb->Write();
  crv_coinc_angle_T2_mix2bb->Write();
  crv_coinc_angle_T3_mix2bb->Write();
  crv_coinc_angle_T4_mix2bb->Write();
  crv_coinc_angle_T5_mix2bb->Write();
  crv_coinc_angle_E1_mix2bb->Write();
  crv_coinc_angle_E2_mix2bb->Write();
  crv_coinc_angle_U1_mix2bb->Write();
  crv_coinc_angle_D1_mix2bb->Write();
  crv_coinc_angle_D2_mix2bb->Write();
  crv_coinc_angle_D3_mix2bb->Write();
  crv_coinc_angle_D4_mix2bb->Write();
  crv_coinc_angle_C1_mix2bb->Write();
  crv_coinc_angle_C2_mix2bb->Write();
  crv_coinc_angle_C3_mix2bb->Write();
  crv_coinc_angle_C4_mix2bb->Write();

  h_sector_number_coincs->Write();
  h_sector_number_matched->Write();
  
  fin_mix2bb->Close();
  fin_mix2bb->Close();
  fout->Write();
  fout->Close();
  
}
      
