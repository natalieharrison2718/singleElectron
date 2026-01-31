
// used to calculate ineffAAAiciency aAAprinnd efficiency of CRV for cosmic source.
// breaks down contributions to inefficiency from electrons, protons, and neutrons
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
#include "Defines.hh"

using namespace std;
using namespace mu2e;

int main(int argc, char* argv[])
{

   gErrorIgnoreLevel = kError;
  
  std::string filein(argv[1]);
  std::string fileout(argv[2]);

  std::string fileout2 = filein;
  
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

  //  ofstream print2;
  //print2.open(fileout_printname.c_str());
  
  TFile *fin = TFile::Open(filein.c_str());

  TTreeReader myReader("outTree",fin);
  
  TTreeReaderValue<float> my_trkfit_mom_R(myReader,"trkfit_mom_R");
  TTreeReaderValue<float> my_trkfit_time(myReader,"trkfit_time");
  TTreeReaderValue<int> my_pdg_parent(myReader,"pdg_parent");
  TTreeReaderValue<int> my_pdg_child(myReader,"pdg_child");
  TTreeReaderValue<int> my_event_num(myReader,"event_num");
  TTreeReaderValue<int> my_event_subrun(myReader,"event_subrun");
  TTreeReaderValue<std::vector<mu2e::CrvHitInfoReco>> my_crvcoincs(myReader,"crvcoincs_reco");
  TTreeReaderValue<std::vector<mu2e::CrvHitInfoMC>> my_crvcoincs_mc(myReader,"crvcoincs_mc");
  TTreeReaderValue<int> my_sector_number(myReader,"sector_number");

  

  TH1F *total_nevents_all_no_mom_cut[3], *total_nevents_all_no_mom_cut_veto[3], *total_nevents_all_no_mom_cut_unveto[3], *total_nevents_all_no_mom_cut_unveto_proton[3], *total_nevents_all_no_mom_cut_unveto_muon[3], *total_nevents_all_no_mom_cut_unveto_neutron[3];

  total_nevents_all_no_mom_cut[0] = new TH1F("total_nevents_all_no_mom_cut_85_200","total_nevents_all_no_mom_cut_85_200",100,0,100);
  total_nevents_all_no_mom_cut_veto[0] = new TH1F("total_nevents_all_no_mom_cut_veto_85_200","total_nevents_all_no_mom_cut_veto_85_200",100,0,100);
  total_nevents_all_no_mom_cut_unveto[0] = new TH1F("total_nevents_all_no_mom_cut_unveto_85_200","total_nevents_all_no_mom_cut_unveto_85_200",100,0,100);
  total_nevents_all_no_mom_cut_unveto_proton[0] = new TH1F("total_nevents_all_no_mom_cut_unveto_85_200_proton","total_nevents_all_no_mom_cut_unveto_85_200_proton",100,0,100);
  total_nevents_all_no_mom_cut_unveto_muon[0] = new TH1F("total_nevents_all_no_mom_cut_unveto_85_200_muon","total_nevents_all_no_mom_cut_unveto_85_200_muon",100,0,100);
  total_nevents_all_no_mom_cut_unveto_neutron[0] = new TH1F("total_nevents_all_no_mom_cut_unveto_85_200_neutron","total_nevents_all_no_mom_cut_unveto_85_200_neutron",100,0,100);

  
  total_nevents_all_no_mom_cut[1] = new TH1F("total_nevents_all_no_mom_cut_100_110","total_nevents_all_no_mom_cut_100_110",100,0,100);
  total_nevents_all_no_mom_cut_veto[1] = new TH1F("total_nevents_all_no_mom_cut_veto_100_110","total_nevents_all_no_mom_cut_veto_100_110",100,0,100);
  total_nevents_all_no_mom_cut_unveto[1] = new TH1F("total_nevents_all_no_mom_cut_unveto_100_110","total_nevents_all_no_mom_cut_unveto_100_110",100,0,100);
  total_nevents_all_no_mom_cut_unveto_proton[1] = new TH1F("total_nevents_all_no_mom_cut_unveto_100_110_proton","total_nevents_all_no_mom_cut_unveto_100_110_proton",100,0,100);
  total_nevents_all_no_mom_cut_unveto_muon[1] = new TH1F("total_nevents_all_no_mom_cut_unveto_100_110_muon","total_nevents_all_no_mom_cut_unveto_100_110_muon",100,0,100);
  total_nevents_all_no_mom_cut_unveto_neutron[1] = new TH1F("total_nevents_all_no_mom_cut_unveto_100_110_neutron","total_nevents_all_no_mom_cut_unveto_100_110_neutron",100,0,100);

  total_nevents_all_no_mom_cut[2] = new TH1F("total_nevents_all_no_mom_cut_signal","total_nevents_all_no_mom_cut_signal",100,0,100);
  total_nevents_all_no_mom_cut_veto[2] = new TH1F("total_nevents_all_no_mom_cut_veto_signal","total_nevents_all_no_mom_cut_veto_signal",100,0,100);
  total_nevents_all_no_mom_cut_unveto[2] = new TH1F("total_nevents_all_no_mom_cut_unveto_signal","total_nevents_all_no_mom_cut_unveto_signal",100,0,100);
  total_nevents_all_no_mom_cut_unveto_proton[2] = new TH1F("total_nevents_all_no_mom_cut_unveto_signal_proton","total_nevents_all_no_mom_cut_unveto_signal_proton",100,0,100);
  total_nevents_all_no_mom_cut_unveto_muon[2] = new TH1F("total_nevents_all_no_mom_cut_unveto_signal_muon","total_nevents_all_no_mom_cut_unveto_signal_muon",100,0,100);
  total_nevents_all_no_mom_cut_unveto_neutron[2] = new TH1F("total_nevents_all_no_mom_cut_unveto_signal_neutron","total_nevents_all_no_mom_cut_unveto_signal_neutron",100,0,100);

  
  // yes this technically goes to 108... oh well
  float thresholds[100];

  // 8 is the min default PEs
  for (int i = 0; i < 100; i++)
    {
      thresholds[i] = ((float) (8 + i*1));
    }
  
  while(myReader.Next()){

    float trkfit_mom_R = *my_trkfit_mom_R;
    float trkfit_time = *my_trkfit_time;
    int pdg_parent = *my_pdg_parent;
    int pdg_child = *my_pdg_child;
    int event_num = *my_event_num;
    int event_subrun = *my_event_subrun;
    std::vector<mu2e::CrvHitInfoReco> crvcoincs = *my_crvcoincs;
    std::vector<mu2e::CrvHitInfoMC> crvcoincsmc = *my_crvcoincs_mc;
    int sector_number = *my_sector_number;

    // check all coincidences are in allowed crv coinc time frame. 
    bool considerEvent = false;
    bool passCoincCuts = false;
    bool passTimeCut = false;
    bool passCRV = true;
    int size = 0;

    //    for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++) {
     
    //  mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(crvcoinc_index);

      /*
      if (crvcoinc.timeStart > 450 && crvcoinc.timeStart < 1550 && crvcoinc.timeEnd < 1690)
	{
	  size++;
	}
    }

    if (size == crvcoincs.size())
      {
	considerEvent = true;
      }

      */
    if (crvcoincs.size() == 0)
      passCoincCuts = true;
    
    //    if (considerEvent == true)
    //  {
	// looking at three momentum ranges
	for (int mom_range_index = 0; mom_range_index < 3; mom_range_index++)
	  {
	    float p_min, p_max;
	    
	    if (mom_range_index == 0)
	      {
		p_min = 85;
		p_max = 200;
	      }
	    else if (mom_range_index == 1)
	      {
		p_min = 100;
		p_max = 110;
	      }
	    else if (mom_range_index == 2)
	      {
		p_min = 103.6;
		p_max = 104.9;
	      }
	    int num = 0;
	    if (trkfit_mom_R > p_min && trkfit_mom_R < p_max)
	      {

		std::vector<std::pair<mu2e::CrvHitInfoReco, mu2e::CrvHitInfoMC>> pairs;


		for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++) {
		  std::pair<mu2e::CrvHitInfoReco, mu2e::CrvHitInfoMC> coinc_pair = {crvcoincs.at(crvcoinc_index),crvcoincsmc.at(crvcoinc_index)};
		  pairs.push_back(coinc_pair);
		}
		
		std::sort(pairs.begin(),pairs.end(),[trkfit_time](std::pair<mu2e::CrvHitInfoReco, mu2e::CrvHitInfoMC>  pair_a, std::pair<mu2e::CrvHitInfoReco, mu2e::CrvHitInfoMC> pair_b) {
		  return TMath::Abs((trkfit_time - pair_a.first.time) - 48.2) < TMath::Abs((trkfit_time - pair_b.first.time) - 48.2);
		});
		
		if (crvcoincs.size() > 0)
		  {

		    
				    
		    
		    
                    mu2e::CrvHitInfoReco crvcoinc = pairs.at(0).first;
                    mu2e::CrvHitInfoMC crvcoincmc = pairs.at(0).second;
		    
		    
                    float min_dT = trkfit_time - crvcoinc.time;
		    
		    if (crvcoinc.PEs/crvcoinc.nHits > 25 && crvcoinc.timeEnd - crvcoinc.timeStart < 175 && crvcoinc.nHits >=15)
                      {
			
			passCoincCuts == true;
		      }

		    if (crvcoinc.timeEnd < 1680 && crvcoinc.timeStart > 450)
		      passTimeCut = true;
		    

		    // CRV timing cut: separate by sectors first, then by before/after ST
		    // values derived for 48.2, make them flexible to be derived to peak of histogram
		    // automate it to find values for any peak?


		    passCRV =  pass_sector_crv_time_cut(crvcoinc, trkfit_time);

		      /*
		    //if (crvcoinc.sectorType == 3)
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
			
		  }
		      
		//int num = 0;
		// go over each threshold	    
		for (int threshold_index = 0; threshold_index < 100; threshold_index++)
		  {
		    //		    int num  = 0;
		    
		    float threshold = thresholds[threshold_index];
		    bool hasCoinc = false;
		    //bool passCRV = true;
		    
		    //mu2e::CrvHitInfoMC crvcoinc = pairs.at(0).second;
		    //float t_window_high = 143.;
		    
		    // now corsika and mix2bb use same window cut
		    //if (trkfit_time > crvcoinc.timeStart - t_window_low  && trkfit_time < crvcoinc.timeEnd + t_window_high)
		    //if (trkfit_time > crvcoinc.time - t_window_low  && trkfit_time < crvcoinc.time + t_window_high)
		    //if (trkfit_time - crvcoinc.time < 143 && trkfit_time - crvcoinc.time > -81)
		    //		     if (TMath::Abs(trkfit_time - crvcoinc.time) < 150)
		    //{
		    // passCRV = false;
		    //}
		    
		    //		    for (int crvcoinc_index = 0; crvcoinc_index < crvcoincs.size(); crvcoinc_index++) {			  
		      // first get PEsPerLayerPer Side and organize them in array. length always 4. 
		    float PEsInSide0[4] = {0,0,0,0}; 
		    float PEsInSide1[4] = {0,0,0,0};

		    if (crvcoincs.size() > 0 && (crvcoincs.size() == crvcoincsmc.size()))
		      {

			mu2e::CrvHitInfoReco crvcoinc = pairs.at(0).first;
			mu2e::CrvHitInfoMC crvcoincmc = pairs.at(0).second;
			
			for (int i_side = 0; i_side < mu2e::CRVId::nSidesPerBar; i_side++)
			  {
			    
			    for (int i_layer = 0; i_layer < mu2e::CRVId::nLayers; i_layer++)
			      {
				
				// Calculate layer/side index                                                                           
				int layerSideIndex = i_layer * mu2e::CRVId::nSidesPerBar + i_side;
				// Get sidePEsPerLayer                                                                                                       
				float sidePEsPerLayer = crvcoinc.sidePEsPerLayer[layerSideIndex];
				
				if(i_side==0)
				  {
				    PEsInSide0[i_layer] = sidePEsPerLayer;
				  }
				else
				  {
				    PEsInSide1[i_layer] = sidePEsPerLayer;
				}
				
				// Get PEsPerLayer
				float PEsPerLayer = crvcoinc.PEsPerLayer[i_layer];
			      }
			    
			  }
			
			int n0 = sizeof(PEsInSide0) / sizeof(PEsInSide0[0]);
			int n1 = sizeof(PEsInSide1) / sizeof(PEsInSide1[0]);
			
			std::sort(PEsInSide0, PEsInSide0 + n0);
			std::sort(PEsInSide1, PEsInSide1 + n1);
			
			/////////////////////////////////////
			
			int sectorType = crvcoinc.sectorType;
			
			// To construct a coincidence:
			// R, L, T2-T5 all require 3/4 to pass PE threshold
			// T1, E, U, D, C require 4/4 ""
			
			if (sectorType ==  1 || sectorType == 2)
			  {
			    if ((PEsInSide0[1] >= threshold || PEsInSide1[1] >= threshold))
			      {
				hasCoinc = true;
			      }
			}
			else if (crvcoinc.sectorType == 3)
			  {
			    // this uses z boundary of the modules
			    if (crvcoinc.pos.Z() > -12351.1 && crvcoinc.pos.Z() < -9867.1)
			      {
				if ((PEsInSide0[0] >= threshold || PEsInSide1[0] >= threshold))
				  {
				    hasCoinc = true;
				  }
			      }
			  else
			    {
			      if ((PEsInSide0[1] >= threshold || PEsInSide1[1] >= threshold))
				{
				  hasCoinc = true;
				}
			    }
			  }
			else if (sectorType >= 4 && sectorType < 9)
			  {
			    if ((PEsInSide0[0] >= threshold || PEsInSide1[0] >= threshold))
			      {
			      hasCoinc = true;
			      }
			  }
			else if (sectorType == 9)
			  {
			    if ((PEsInSide0[0] >= threshold || PEsInSide1[0] >= threshold))
			      {
			      hasCoinc = true;
			      }
			  }
		      }
		    
		    // cases w/ more details on muons and neutrons rates and energies considered in another script. 
		    
		    // 4 cases
		    // passes timing veto, passes PE threshold - was a coincidence, we didn't cut it out
		    // passes timing veto, doesn't pass PE threshold - wasn't a coincidence, we didn't cut it out
		    // fails timing veto, passes PE threshold - was a coincidence, we cut it out
		    // fails timing veto, fails PE threshold - wasn't a coincidence, timing veto doesn't matter. we don't cut it out
		    
		    if ((passCRV == false && hasCoinc == true)) 
		      {
			total_nevents_all_no_mom_cut_veto[mom_range_index]->Fill(threshold);
		      }
		    else if ((passCRV == true) || (passCRV == false && hasCoinc == false)) 
		      { 
			total_nevents_all_no_mom_cut_unveto[mom_range_index]->Fill(threshold);
			
			if (mom_range_index == 0 && threshold == 8)
			  {

			    std::cout << "Event = " << event_num << "\tsubrun = " << event_subrun << "\tmom = " << trkfit_mom_R << "\tparent pdg =" << pdg_parent << "\tcrvcoinc size = " << crvcoincs.size() << std::endl;
			    if (crvcoincs.size() > 0)

			      {
				mu2e::CrvHitInfoReco crvcoinc = pairs.at(0).first;
				mu2e::CrvHitInfoMC crvcoincmc = pairs.at(0).second;
				std::cout << "coinc has dt = trkfit_time - crvcoinc.time = " << -(crvcoinc.time - trkfit_time)<< " and z = " << crvcoincmc.pos.Z() << "\tsector = " << crvcoinc.sectorType << "\tangle =  " << crvcoinc.angle << std::endl;
				num++;
			      }

			    
			  
			    
			  }
			
			if (pdg_parent == 2212 || pdg_parent == -2212)
			  total_nevents_all_no_mom_cut_unveto_proton[mom_range_index]->Fill(threshold);
			else if (pdg_parent == 2112 || pdg_parent == -2112)
			  total_nevents_all_no_mom_cut_unveto_neutron[mom_range_index]->Fill(threshold);
			else if (pdg_parent == 13 || pdg_parent == -13)
			  total_nevents_all_no_mom_cut_unveto_muon[mom_range_index]->Fill(threshold);
			
		      }

		    //		    std::cout << "num = " << num << std::endl;
		    
		    //		    if (passCoincCuts == true)
		      total_nevents_all_no_mom_cut[mom_range_index]->Fill(threshold);
		  }


		//		std::cout << "num = " << num << std::endl;
		
		
	      }
	    //	    std::cout << "num = " << num << std::endl;                                                                 
	  }
	//	
	//	}
  }



  TFile *fout = new TFile(fileout_name.c_str(),"RECREATE");

  TEfficiency *pEff_veto_no_mom_cut[3];
  TEfficiency *pEff_unveto_no_mom_cut[3];

  
  for (int mom_range_index = 0; mom_range_index < 3; mom_range_index++)
    {
      pEff_veto_no_mom_cut[mom_range_index] = new TEfficiency(*total_nevents_all_no_mom_cut_veto[mom_range_index],*total_nevents_all_no_mom_cut[mom_range_index]);
      pEff_unveto_no_mom_cut[mom_range_index] = new TEfficiency(*total_nevents_all_no_mom_cut_unveto[mom_range_index],*total_nevents_all_no_mom_cut[mom_range_index]);

      if (mom_range_index == 0)
	{
	  pEff_veto_no_mom_cut[mom_range_index]->SetName("pEff_veto_no_mom_cut_85_200");
	  pEff_unveto_no_mom_cut[mom_range_index]->SetName("pEff_unveto_no_mom_cut_85_200");
	}
      else if (mom_range_index == 1)
	{
	  pEff_veto_no_mom_cut[mom_range_index]->SetName("pEff_veto_no_mom_cut_100_110");
          pEff_unveto_no_mom_cut[mom_range_index]->SetName("pEff_unveto_no_mom_cut_100_110");
	}
      else if (mom_range_index == 2)
	{
	  pEff_veto_no_mom_cut[mom_range_index]->SetName("pEff_veto_no_mom_cut_signal");
          pEff_unveto_no_mom_cut[mom_range_index]->SetName("pEff_unveto_no_mom_cut_signal");
	}

      pEff_veto_no_mom_cut[mom_range_index]->Write();
      pEff_unveto_no_mom_cut[mom_range_index]->Write();
      total_nevents_all_no_mom_cut[mom_range_index]->Write();
      total_nevents_all_no_mom_cut_veto[mom_range_index]->Write();
      total_nevents_all_no_mom_cut_unveto[mom_range_index]->Write();

      total_nevents_all_no_mom_cut_unveto_proton[mom_range_index]->Write();
      total_nevents_all_no_mom_cut_unveto_neutron[mom_range_index]->Write();
      total_nevents_all_no_mom_cut_unveto_muon[mom_range_index]->Write();
    }
  
  fout->Close();

  // livetimes for signal region: 103.6-104.9 MeV/c
  // CORSIKA and CRY = 1e7 seconds
  // 1 mu2e lifetime = 3.46e6 seconds
  // CORSIKA and CRY livetimes = 2.89 mu2e livetimes
  //
  // for walltime:
  // livetime is 32.2% of walltime
  // Walltime for CORSIKA/CRY = 0.982 years = 11.78 months
  // assuming 30 days/month the livetimes for CORSIKA/CRY = 353.52 days

  float cosmic_livetime_mu2e = 2.89;
  float cosmic_walltime_months = 11.78;
  float cosmic_walltime_days = 353.52;

  std::vector<float> times = {cosmic_livetime_mu2e, cosmic_walltime_months, cosmic_walltime_days};
  

  /*
  ofstream print2;


    print2.open(fileout_printname_latex.c_str());


    print2 << "\begin{table}[]" << std::endl;
    print2 << "\begin{tabular}{p{1.7cm}|p{1.8cm}|p{1.5cm}|p{1.5cm}|p{1.5cm}|p{1.5cm}|p{2cm}|p{2cm}|p{2cm}|p{2cm}|p{2cm}|p{2cm}}" << std::endl;
    print2 << "\textbf{Sample} & Mom Window          & mu2e livetimes & Total count & Total Bkgd rate/livetime & Total Unvetoed e- & \textbf{Unvetoed e- Bkgd/ Run-1 livetime} & \begin{tabular}[c]{@{}l@{}}Unvetoed e-\\      Bkgd/Yr\\      Err Up\end{tabular} & \begin{tabular}[c]{@{}l@{}}Unvetoed e-\\      Bkgd/Yr\\      Err Low\end{tabular} & Efficiency & Eff error up & Eff error low \\" << std::endl;
    print2 << "\hline" << std::endl;
  */
  
  for (int t = 0; t < times.size(); t++)
    {

      
      if (t == 0)
	{
	  print << "Mom Window\t" << "Mu2e Livetime\t" << "Total Count\t" << "Total Bkgd rate\t" << "Total Bkgd rate err\t" << "total vetoed e-\t" << "total unvetoed e-\t" << "unvetoed rate\t" << "unvetoed rate errup\t" << "unvetoed rate errlow\tEfficiency" << "\tEff err up\t" << "Eff err low" << std::endl;
	}
      else if (t == 1)
	{
	  print << "Mom Window\t" << "Months Walltime\t" << "Total Count\t" << "Total Bkgd rate\t" << "Total Bkgd rate err\t" << "total vetoed e-\t" << "total unvetoed e-\t" << "unvetoed rate\t" << "unvetoed rate errup\t" << "unvetoed rate errlow\tEfficiency" << "\tEff err up\t" << "Eff err low" << std::endl;
	}
      else if (t == 2)
	{
	  print << "Mom Window\t" << "Days Walltime\t" << "Total Count\t" << "Total Bkgd rate\t" << "Total Bkgd rate err\t" << "total vetoed e-\t" << "total unvetoed e-\t" << "unvetoed rate\t" << "unvetoed rate errup\t" << "unvetoed rate errlow\tEfficiency" << "\tEff err up\t" << "Eff err low" << std::endl;
	}
     
            
      for (int i = 0; i < 3; i++)
	{
	  float livetime = total_nevents_all_no_mom_cut[i]->GetBinContent(9)/total_nevents_all_no_mom_cut[2]->GetBinContent(9)*times.at(t);
	  if (i == 0)
	    {
	      print << "85-200 MeV/c\t";
	    }
	  else if (i == 1)
	    {
	      print << "100-110 MeV/c\t";
	    }
	  else if (i == 2)
	    {
	      print << "103.6-104.9 MeV/c\t";
	    }
	  
	  // assessed at 8 PEs
	  int nevents = total_nevents_all_no_mom_cut[i]->GetBinContent(9);
	  float total_bkgd_rate = ((float) nevents)/livetime;
	  float err_total_bkgd_rate = TMath::Sqrt((float) nevents)/livetime;
	  int nevents_veto = total_nevents_all_no_mom_cut_veto[i]->GetBinContent(9);
	  int nevents_unveto = total_nevents_all_no_mom_cut_unveto[i]->GetBinContent(9);
	  float unvetoed_rate = ((float) nevents_unveto)/livetime;
	  float unvetoed_rate_err_up = pEff_unveto_no_mom_cut[i]->GetEfficiencyErrorUp(9)*nevents/livetime;
	  float unvetoed_rate_err_low = pEff_unveto_no_mom_cut[i]->GetEfficiencyErrorLow(9)*nevents/livetime;
	  float efficiency = pEff_veto_no_mom_cut[i]->GetEfficiency(9);
	  float efficiency_err_up = pEff_veto_no_mom_cut[i]->GetEfficiencyErrorUp(9);
	  float efficiency_err_low = pEff_veto_no_mom_cut[i]->GetEfficiencyErrorLow(9);
	  
	  print << livetime << "\t" << nevents << "\t" << total_bkgd_rate << "\t" << err_total_bkgd_rate << "\t" << nevents_veto << "\t" << nevents_unveto << "\t" << unvetoed_rate << "\t" << unvetoed_rate_err_up << "\t" << unvetoed_rate_err_low << "\t" << efficiency << "\t" << efficiency_err_up << "\t" << efficiency_err_low << "\n" << std::endl;
	}
    }      
  print.close();

 
  //    print2 << "Inclusive       & 85 - 200 MeV/c      & " <<

  
}
       


