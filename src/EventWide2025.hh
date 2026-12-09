#ifndef EVENTWIDE2025_HH
#define EVENTWIDE2025_HH
#include <string>
#include <memory>
#include <vector>
#include <ROOT/RDataFrame.hxx>
#include "Defines.hh"
//#include "mu2e_namespace.hh"

using namespace mu2e;

class EventWide2025
{
public:
  EventWide2025(std::shared_ptr<ROOT::RDF::RNode> rootdf, std::string event_Type, std::string selection, bool passTriggerBits);

  
  // Different nodes
  std::shared_ptr<ROOT::RDF::RNode> df_root;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_crv;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_trk_cuts;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_trk_cuts_coinc_cuts;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_trk_cuts_coinc_time_cuts;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_all_cuts;
  std::shared_ptr<ROOT::RDF::RNode> df_root_range;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_one_track;
  std::shared_ptr<ROOT::RDF::RNode> df_cuts;
  std::shared_ptr<ROOT::RDF::RNode> df_input_consistent;
  std::shared_ptr<ROOT::RDF::RNode> df_event;
  std::shared_ptr<ROOT::RDF::RNode> df_has_track;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_goodfit_status;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_trigger_bits;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_upstream_veto;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_downstream;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_charge;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_entrance;
  std::shared_ptr<ROOT::RDF::RNode> df_is_electron;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_multitrk_veto;
  std::shared_ptr<ROOT::RDF::RNode> df_var_defn;
  std::shared_ptr<ROOT::RDF::RNode> df_goodRunSubrun;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_trkpid;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_momR;
  std::shared_ptr<ROOT::RDF::RNode> df_pass_signal_momR;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_trkqual;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_t0;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_t0err;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_nactive;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_NST;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_NOPA;
  std::shared_ptr<ROOT::RDF::RNode> df_Nmin1_NST_and_NOPA;

  
};

#endif
