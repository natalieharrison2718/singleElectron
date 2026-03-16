#ifndef EVENTWIDE_HH
#define EVENTWIDE_HH
#include <string>
#include <memory>
#include <vector>
#include <ROOT/RDataFrame.hxx>
#include "Defines.hh"
//#include "mu2e_namespace.hh"

using namespace mu2e;

class EventWide
{
public:
  EventWide(std::shared_ptr<ROOT::RDF::RNode> rootdf, std::string event_Type, std::string selection, std::string crvTimeSelection);

  
  // Different nodes
  std::shared_ptr<ROOT::RDF::RNode> df_root;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_upstream_and_trkpid;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_trk_cuts;
  std::shared_ptr<ROOT::RDF::RNode> df_all;
  std::shared_ptr<ROOT::RDF::RNode> df_root_range;
  std::shared_ptr<ROOT::RDF::RNode> df_cuts;
  std::shared_ptr<ROOT::RDF::RNode> df_event;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_upstream;
  std::shared_ptr<ROOT::RDF::RNode> df_var_defn;
  std::shared_ptr<ROOT::RDF::RNode> df_goodRunSubrun;
  std::shared_ptr<ROOT::RDF::RNode> df_nactive;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_t0;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_t0err;
  std::shared_ptr<ROOT::RDF::RNode> df_lh_maxr;
  std::shared_ptr<ROOT::RDF::RNode> df_lh_maxr_after_cuts;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_d0;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_tandip;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_pre_trkqual;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_trkqual;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_calo_hit;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_trkpid;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_crv;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_momR;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_signal_momR;
  std::shared_ptr<ROOT::RDF::RNode> df_physics_cuts;  
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_trkqual;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_t0;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_t0err;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_nactive;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_d0;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_tandip;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_maxr;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_other;


  std::shared_ptr<ROOT::RDF::RNode> df_lh_maxr_coinc_time_cuts;
  

  
};

#endif
