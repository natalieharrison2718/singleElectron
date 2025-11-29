#include "TFile.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TTreeReaderArray.h"
#include <iostream>
#include <fstream>
#include "TChain.h"

void generateListEvents(std::string input, std::string outfile)
{

  TChain chain("EventNtuple/ntuple");

  std::ifstream infile(input.c_str());
  std::string filename;

  while (std::getline(infile, filename)) {
    // Optionally trim whitespace here                                       
    std::cout << "filename = " << filename << std::endl;
    if (!filename.empty()) {
        chain.Add(filename.c_str());
    }
  }

  
  //  TFile *fin = TFile::Open(infile.c_str());

  TTreeReader myReader(&chain);

  TTreeReaderValue<int> my_event_num(myReader,"event");
  TTreeReaderValue<int> my_event_subrun(myReader,"subrun");
  
  std::ofstream outputFile(outfile.c_str());



  while (myReader.Next()) {
    int event_num = *my_event_num;
    int event_subrun = *my_event_subrun;
    
    outputFile << event_num << "\t" << event_subrun << std::endl;
    
    
    }

  
  outputFile.close();
}
    

    
    
