/*
  EventWide2025.cc

  Event-level RDataFrame analysis pipeline.

  Pipeline:
    1. Build all valid front/PFront candidates with makeTrackEvent().
    2. Keep one canonical std::vector<TrackEvent>.
    3. Carry std::vector<std::size_t> indices through every preselection
       and cut stage.
    4. Apply progressive cuts one stage at a time for Report() cutflow.
    5. Enforce exactly one surviving candidate only at the end.
    6. Define trackEvent0 only after that final uniqueness requirement.

  Notes:
    - No plane arrays are passed to makeTrackEvent().
    - TrackEvent objects are not copied by each cut stage.
    - The final size()==1 filter is exactly_one_track_after_all_cuts.
*/

#include "EventWide2025.hh"

#include <algorithm>
#include <cmath>
#include <functional>
#include <fstream>
#include <iostream>
#include <nlohmann/json.hpp>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "ROOT/RVec.hxx"
#include "TBranch.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"
#include "TTreeReaderValue.h"

using namespace mu2e;
using nlohmann::json;

namespace {

using Track = mu2e::TrackEvent;
using TrackVector = std::vector<Track>;
using TrackIndices = mu2e::TrackEventIndices;
using TrackPredicate = std::function<bool(const Track&)>;

float getTrackCutVariable(
    const Track& track,
    const std::string& variable)
{
    if (variable == "trkquality") {
        return track.get_trkqual();
    }

    if (variable == "trkpid_score") {
        return track.get_trkpid_score();
    }

    if (variable == "nactive") {
        return static_cast<float>(track.get_nactive0());
    }

    if (variable == "t0err") {
        return track.get_t0err();
    }

    if (variable == "lh_t0err") {
      return track.get_lh_t0err();
    }
    
    if (variable == "NST") {
        return static_cast<float>(track.get_trk_nstup() + track.get_trk_nstdown());
    }

    if (variable == "st_boundary") {
        return track.get_st_boundary() ? 1.0f : 0.0f;
    }

    if (variable == "NOPA") {
        return static_cast<float>(track.get_trk_opainter());
    }

    if (variable == "TSDA") {
        return static_cast<float>(track.get_trk_tsdainter());
    }

    if (variable == "trkfit_time") {
        return track.get_trkfit_time();
    }

    if (variable == "lh_tandip") {
        return track.get_loophelix_tanDip();
    }

    if (variable == "lh_d0") {
        return track.get_loophelix_d0();
    }

    if (variable == "lh_d0_abs") {
        return std::fabs(track.get_loophelix_d0());
    }

    if (variable == "lh_maxr") {
        return track.get_loophelix_maxr();
    }

    if (variable == "trkfit_mom_R") {
        return track.get_trkfit_mom().R();
    }

    if (variable == "charge") {
        return static_cast<float>(track.get_charge());
    }

    throw std::runtime_error("Unknown TrackEvent cut variable '" + variable + "'");
}

bool compareCutValues(
    float lhs,
    const std::string& op,
    float rhs)
{
    if (op == "<") return lhs < rhs;
    if (op == "<=") return lhs <= rhs;
    if (op == ">") return lhs > rhs;
    if (op == ">=") return lhs >= rhs;
    if (op == "==") return lhs == rhs;
    if (op == "!=") return lhs != rhs;
    throw std::runtime_error("Unsupported track cut operator '" + op + "'");
}

TrackPredicate buildJsonPredicate(
    const std::string& cutName,
    const json& spec,
    const std::unordered_map<std::string, float>& configuredCuts)
{
    if (spec.contains("expr")) {
        throw std::runtime_error("Raw JSON expression cuts are not supported for vector TrackEvent filtering. Rewrite trk_cuts['" + cutName + "'] using var/op/value or var/op/value_var. For |d0| use var='lh_d0_abs'.");
    }

    if (!spec.contains("var") || !spec["var"].is_string()) {
        throw std::runtime_error("trk_cuts['" + cutName + "'] requires string field 'var'");
    }

    if (!spec.contains("op") || !spec["op"].is_string()) {
        throw std::runtime_error("trk_cuts['" + cutName + "'] requires string field 'op'");
    }

    const std::string variable = spec["var"].get<std::string>();
    const std::string op = spec["op"].get<std::string>();
    const bool allowAnyIfNegative = spec.value("allow_any_if_negative", false);
    const std::string controlVariable = spec.value("control_var", variable + "_cut");

    auto configuredValue = [&](const std::string& name) -> float {
        const auto it = configuredCuts.find(name);
        if (it == configuredCuts.end()) {
            throw std::runtime_error("Unknown configured cut value '" + name + "' used by trk_cuts['" + cutName + "']");
        }
        return it->second;
    };

    auto readOperand = [&](const json& operand, const std::string& field) -> float {
        if (operand.is_number()) return operand.get<float>();
        if (operand.is_string()) return configuredValue(operand.get<std::string>());
        throw std::runtime_error("trk_cuts['" + cutName + "']." + field + " must be a number or configured cut name");
    };

    if (op == "between") {
        if (!spec.contains("min") || !spec.contains("max")) {
            throw std::runtime_error("trk_cuts['" + cutName + "'] with op='between' requires min and max");
        }
        const float minimum = readOperand(spec["min"], "min");
        const float maximum = readOperand(spec["max"], "max");
        return [variable, minimum, maximum](const Track& track) {
            const float value = getTrackCutVariable(track, variable);
            return value > minimum && value < maximum;
        };
    }

    float rhs = 0.0f;
    if (spec.contains("value_var")) {
        if (!spec["value_var"].is_string()) {
            throw std::runtime_error("trk_cuts['" + cutName + "'].value_var must be a string");
        }
        rhs = configuredValue(spec["value_var"].get<std::string>());
    } else if (spec.contains("value")) {
        rhs = readOperand(spec["value"], "value");
    } else {
        throw std::runtime_error("trk_cuts['" + cutName + "'] requires value or value_var");
    }

    float controlValue = 0.0f;
    if (allowAnyIfNegative) {
        const auto controlIt = configuredCuts.find(controlVariable);
        if (controlIt != configuredCuts.end()) {
            controlValue = controlIt->second;
        }
    }

    return [variable, op, rhs, allowAnyIfNegative, controlValue](const Track& track) {
        if (allowAnyIfNegative && controlValue < -0.5f) {
            return true;
        }
        return compareCutValues(getTrackCutVariable(track, variable), op, rhs);
    };
}

} // namespace

EventWide2025::EventWide2025(std::shared_ptr<ROOT::RDF::RNode> rootdf, std::string track_Type, std::string selection) {
    gErrorIgnoreLevel = kError;
    df_root = rootdf;

    float nactive_cut = -1.0f;
    float demfit_t0_min_cut = -999.0f;
    float demfit_t0_max_cut = -999.0f;
    float tandip_min_cut = -999.0f;
    float tandip_max_cut = -999.0f;
    float trkqual_cut = -999.0f;
    float trkpid_cut = -1.0f;
    float t0err_cut = 9999.0f;
    float sig_mom_cut = -1.0f;
    float ext_mom_cut = -1.0f;
    float upstream_cut = -1.0f;
    float NST_cut = -1.0f;
    float st_boundary_cut = -1.0f;
    float NOPA_cut = -1.0f;
    float TSDA_cut = -1.0f;
    float lh_maxr_min_cut = -999.0f;
    float lh_maxr_max_cut = -999.0f;
    float lh_d0_min_cut = -99999.0f;
    float lh_d0_max_cut = 99999.0f;
    float d0_cut = -999.0f;
    float coincidence_cut = -999.0f;

    std::unordered_map<std::string, json> trk_cut_specs;
    std::vector<std::string> trk_cut_order = {"trkqual", "trkpid_score", "nactive", "t0err", "NST", "st_boundary", "NOPA", "TSDA","trkfit_time", "lh_tandip", "lh_d0", "lh_maxr"};

    const std::string jsonName = "../cuts/" + selection + ".json";
    std::ifstream input(jsonName);

    if (!input) {
        std::cerr << "Warning: could not open cuts JSON file '" << jsonName << "'. Using default cuts." << std::endl;
    } else {
        try {
            json document = json::parse(input);
            json config = document;
            if (document.contains(selection) && document[selection].is_object()) {
                config = document[selection];
            }

            nactive_cut = config.value("cut_nactive", nactive_cut);
            demfit_t0_min_cut = config.value("cut_demfit_t0_min", demfit_t0_min_cut);
            demfit_t0_max_cut = config.value("cut_demfit_t0_max", demfit_t0_max_cut);
            tandip_min_cut = config.value("cut_min_tandip", tandip_min_cut);
            tandip_max_cut = config.value("cut_max_tandip", tandip_max_cut);
            t0err_cut = config.value("cut_t0err", t0err_cut);
            trkqual_cut = config.value("cut_trkqual", trkqual_cut);
            trkpid_cut = config.value("cut_trkpid", trkpid_cut);
            upstream_cut = config.value("cut_upstream", upstream_cut);
            NST_cut = config.value("cut_NST", NST_cut);
	    st_boundary_cut = config.value("cut_st_boundary", st_boundary_cut);
            NOPA_cut = config.value("cut_NOPA", NOPA_cut);
	    TSDA_cut = config.value("cut_TSDA", TSDA_cut);
	    lh_maxr_min_cut = config.value("cut_lh_maxr_min", lh_maxr_min_cut);
            lh_maxr_max_cut = config.value("cut_lh_maxr_max", lh_maxr_max_cut);
            lh_d0_min_cut = config.value("cut_lh_d0_min", lh_d0_min_cut);
            lh_d0_max_cut = config.value("cut_lh_d0_max", lh_d0_max_cut);
            d0_cut = config.value("cut_d0", d0_cut);
            coincidence_cut = config.value("cut_coincidence", coincidence_cut);

            if (config.contains("trk_cuts") && config["trk_cuts"].is_object()) {
                for (auto it = config["trk_cuts"].begin(); it != config["trk_cuts"].end(); ++it) {
                    if (!it.value().is_object()) {
                        throw std::runtime_error("trk_cuts['" + it.key() + "'] must be an object");
                    }
                    trk_cut_specs[it.key()] = it.value();
                }
            }

            if (config.contains("trk_cut_order") && config["trk_cut_order"].is_array()) {
                trk_cut_order.clear();
                for (const auto& item : config["trk_cut_order"]) {
                    if (item.is_string()) {
                        trk_cut_order.push_back(item.get<std::string>());
                    }
                }
                if (trk_cut_order.empty()) {
                    throw std::runtime_error("trk_cut_order is present but empty");
                }
            }
        } catch (const std::exception& error) {
            std::cerr << "Error parsing cuts JSON '" << jsonName << "': " << error.what() << ". Using default cuts." << std::endl;
            trk_cut_specs.clear();
        }
    }

    int requestedTrackPid = -1;
    if (track_Type == "electron") requestedTrackPid = 11;
    else if (track_Type == "muon") requestedTrackPid = 13;

    df_cuts = std::make_shared<ROOT::RDF::RNode>(( *df_root )
        .Define("nactive_cut", [nactive_cut]{ return nactive_cut; })
        .Define("demfit_t0_min_cut", [demfit_t0_min_cut]{ return demfit_t0_min_cut; })
        .Define("demfit_t0_max_cut", [demfit_t0_max_cut]{ return demfit_t0_max_cut; })
        .Define("tandip_min_cut", [tandip_min_cut]{ return tandip_min_cut; })
        .Define("tandip_max_cut", [tandip_max_cut]{ return tandip_max_cut; })
        .Define("t0err_cut", [t0err_cut]{ return t0err_cut; })
        .Define("trkqual_cut", [trkqual_cut]{ return trkqual_cut; })
        .Define("trkpid_cut", [trkpid_cut]{ return trkpid_cut; })
        .Define("sig_mom_cut", [sig_mom_cut]{ return sig_mom_cut; })
        .Define("ext_mom_cut", [ext_mom_cut]{ return ext_mom_cut; })
        .Define("upstream_cut", [upstream_cut]{ return upstream_cut; })
	.Define("NST_cut", [NST_cut]{ return NST_cut; })
	.Define("st_boundary_cut", [st_boundary_cut]{ return st_boundary_cut; })
        .Define("NOPA_cut", [NOPA_cut]{ return NOPA_cut; })
	.Define("TSDA_cut", [TSDA_cut]{ return TSDA_cut; })
        .Define("requested_trkpid", [requestedTrackPid]{ return requestedTrackPid; })
        .Define("lh_maxr_min_cut", [lh_maxr_min_cut]{ return lh_maxr_min_cut; })
        .Define("lh_maxr_max_cut", [lh_maxr_max_cut]{ return lh_maxr_max_cut; })
        .Define("lh_d0_min_cut", [lh_d0_min_cut]{ return lh_d0_min_cut; })
        .Define("lh_d0_max_cut", [lh_d0_max_cut]{ return lh_d0_max_cut; })
        .Define("d0_cut", [d0_cut]{ return d0_cut; })
        .Define("coincidence_cut", [coincidence_cut]{ return coincidence_cut; }));


    df_has_track =
    std::make_shared<ROOT::RDF::RNode>(
        (*df_cuts)
            .Filter(
                [](const ROOT::VecOps::RVec<Int_t>& trk_status) {
                    return !trk_status.empty();
                },
                {"trk.status"},
                {"has_raw_track"}));
    
    df_event = std::make_shared<ROOT::RDF::RNode>(( *df_cuts )
        .Define("w", []{ return 1.0f; })
        .Define("event_number", [](int event){ return event; }, {"event"})
        .Define("tracksEvent", [](
            const std::vector<std::vector<mu2e::SimInfo>>& trkmcsim,
            const std::vector<std::vector<mu2e::SurfaceStepInfo>>& trksegsmc,
            const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
            const std::vector<std::vector<mu2e::LoopHelixInfo>>& loopHelixInfo,
            const ROOT::VecOps::RVec<Int_t>& nhits,
            const ROOT::VecOps::RVec<Int_t>& nactive,
            const ROOT::VecOps::RVec<Float_t>& trkqual,
            const ROOT::VecOps::RVec<Int_t>& trk_status,
            int event_num,
            int event_run,
            int event_subrun,
            const ROOT::VecOps::RVec<Int_t>& track_pdg,
            int sectorNumber,
            const ROOT::VecOps::RVec<Float_t>& track_fitcon,
            const ROOT::VecOps::RVec<Int_t>& track_goodfit,
            const ROOT::VecOps::RVec<Int_t>& track_nmatactive,
            const ROOT::VecOps::RVec<Int_t>& track_nnullambig,
            const ROOT::VecOps::RVec<Float_t>& calo_edep,
            const ROOT::VecOps::RVec<Float_t>& calo_dt,
            const ROOT::VecOps::RVec<Int_t>& trkmc_nstup,
            const ROOT::VecOps::RVec<Int_t>& trkmc_nstdown,
            const ROOT::VecOps::RVec<Int_t>& trkmc_nipaup,
            const ROOT::VecOps::RVec<Int_t>& trkmc_nipadown,
            const ROOT::VecOps::RVec<Int_t>& trk_nstup,
            const ROOT::VecOps::RVec<Int_t>& trk_nstdown,
            const ROOT::VecOps::RVec<Int_t>& trk_nipaup,
            const ROOT::VecOps::RVec<Int_t>& trk_nipadown,
            const ROOT::VecOps::RVec<Bool_t>& trk_opainter,
	    const ROOT::VecOps::RVec<Bool_t>& trk_tsdainter,
            const ROOT::VecOps::RVec<Float_t>& trkpid) -> TrackVector {
                return makeTrackEvent(trkmcsim, trksegsmc, trkSegsInfo, loopHelixInfo,
                    nhits, nactive, trkqual, trk_status, event_num, event_run, event_subrun,
                    track_pdg, sectorNumber, track_fitcon, track_goodfit, track_nmatactive,
                    track_nnullambig, calo_edep, calo_dt, trkmc_nstup, trkmc_nstdown,
                    trkmc_nipaup, trkmc_nipadown, trk_nstup, trk_nstdown, trk_nipaup,
				      trk_nipadown, trk_opainter, trk_tsdainter, trkpid);
            },
            {"trkmcsim", "trksegsmc", "trksegs", "trksegpars_lh", "trk.nhits", "trk.nactive", "trkqual.result", "trk.status",
             "event", "run", "subrun", "trk.pdg", "crvsummarymc.sectorNumber", "trk.fitcon", "trk.goodfit",
             "trk.nmatactive", "trk.nnullambig", "trkcalohit.edep", "trkcalohit.dt", "trkmc.nstup", "trkmc.nstdown",
             "trkmc.nipaup", "trkmc.nipadown", "trk.nstup", "trk.nstdown", "trk.nipaup", "trk.nipadown", "trk.opainter",  "trk.tsdainter","trkpid.result"})
        .Define("tracksEvent_indices", [](const TrackVector& tracks){ return make_track_event_indices(tracks); }, {"tracksEvent"})
        .Filter([](const TrackVector& tracks){ return !tracks.empty(); }, {"tracksEvent"}, {"passConstruction"}));

    df_pass_goodfit_status = std::make_shared<ROOT::RDF::RNode>(( *df_event )
        .Define("tracksEvent_pass_goodfit_status", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t) {
                return is_good_track(t.get_trk_status(), t.get_trk_goodfit());
            });
        }, {"tracksEvent", "tracksEvent_indices"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_goodfit_status"}, {"pass_goodfit_and_status"}));

    df_pass_entrance = std::make_shared<ROOT::RDF::RNode>(( *df_pass_goodfit_status )
        .Define("tracksEvent_pass_entrance", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return t.get_pass_entrance() > 0; });
        }, {"tracksEvent", "tracksEvent_pass_goodfit_status"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_entrance"}, {"pass_entrance"}));

    df_is_electron = std::make_shared<ROOT::RDF::RNode>(( *df_pass_entrance )
        .Define("tracksEvent_is_electron", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return std::abs(t.get_track_pdg()) == 11; });
        }, {"tracksEvent", "tracksEvent_pass_entrance"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_is_electron"}, {"pass_is_electron"}));

    df_pass_downstream = std::make_shared<ROOT::RDF::RNode>(( *df_is_electron )
        .Define("tracksEvent_pass_downstream", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return t.get_upstream() == 0; });
        }, {"tracksEvent", "tracksEvent_is_electron"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_downstream"}, {"pass_is_downstream"}));

    df_pass_charge = std::make_shared<ROOT::RDF::RNode>(( *df_pass_downstream )
        .Define("tracksEvent_pass_charge", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return t.get_charge() < 0; });
        }, {"tracksEvent", "tracksEvent_pass_downstream"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_charge"}, {"pass_charge"}));

    df_pass_trigger_bits = std::make_shared<ROOT::RDF::RNode>(
							      (*df_pass_charge)
							      .Filter(
								      [](bool trig_cpr_TrkDe_80m70p, bool trig_apr_TrkDe_80m70p) -> bool {
									return trig_cpr_TrkDe_80m70p || trig_apr_TrkDe_80m70p;
								      },
								      {"trig_cpr_TrkDe_80m70p", "trig_apr_TrkDe_80m70p"},
								      {"pass trigger bits"}
								      )
							      );

    df_pass_upstream_veto = std::make_shared<ROOT::RDF::RNode>(( *df_pass_trigger_bits )
        .Define("tracksEvent_pass_upstream_veto", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return t.get_upstream_veto() > 0; });
        }, {"tracksEvent", "tracksEvent_pass_charge"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_upstream_veto"}, {"pass_upstream_veto"}));

    df_pass_multitrk_veto = std::make_shared<ROOT::RDF::RNode>(( *df_pass_upstream_veto )
        .Define("tracksEvent_pass_multitrk_veto", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return t.get_no_multi_trk_veto() == 1; });
        }, {"tracksEvent", "tracksEvent_pass_upstream_veto"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_multitrk_veto"}, {"pass_multitrk_veto"}));


  const std::unordered_map<std::string, float> configuredCuts = {
        {"nactive_cut", nactive_cut}, {"demfit_t0_min_cut", demfit_t0_min_cut}, {"demfit_t0_max_cut", demfit_t0_max_cut},
        {"tandip_min_cut", tandip_min_cut}, {"tandip_max_cut", tandip_max_cut}, {"trkqual_cut", trkqual_cut},
        {"trkpid_cut", trkpid_cut}, {"t0err_cut", t0err_cut}, {"sig_mom_cut", sig_mom_cut}, {"ext_mom_cut", ext_mom_cut},
        {"upstream_cut", upstream_cut}, {"NST_cut", NST_cut}, {"st_boundary_cut", st_boundary_cut}, {"NOPA_cut", NOPA_cut},
        {"lh_maxr_min_cut", lh_maxr_min_cut}, {"lh_maxr_max_cut", lh_maxr_max_cut},
        {"lh_d0_min_cut", lh_d0_min_cut}, {"lh_d0_max_cut", lh_d0_max_cut},
        {"d0_cut", d0_cut}, {"coincidence_cut", coincidence_cut}
    };

    auto makeDefaultPredicate = [&](const std::string& cutName) -> TrackPredicate {
        if (cutName == "trkqual") return [trkqual_cut](const Track& t){ return t.get_trkqual() > trkqual_cut; };
        if (cutName == "trkpid_score") return [trkpid_cut](const Track& t){ return t.get_trkpid_score() > trkpid_cut; };
        if (cutName == "nactive") return [nactive_cut](const Track& t){ return t.get_nactive0() >= nactive_cut; };
        if (cutName == "t0err") return [t0err_cut](const Track& t){ return t.get_t0err() < t0err_cut; };
        if (cutName == "NST") return [NST_cut](const Track& t){ return (t.get_trk_nstup() + t.get_trk_nstdown()) > NST_cut; };
	if (cutName == "st_boundary") return [st_boundary_cut](const Track& t){ return t.get_st_boundary() > st_boundary_cut; };
        if (cutName == "NOPA") return [NOPA_cut](const Track& t){ return (NOPA_cut < -0.5f) || (t.get_trk_opainter() == static_cast<int>(NOPA_cut)); };
	if (cutName == "TSDA") return [TSDA_cut](const Track& t){ return (TSDA_cut < -0.5f) || (t.get_trk_tsdainter() == static_cast<int>(TSDA_cut)); };
	if (cutName == "trkfit_time") return [demfit_t0_min_cut, demfit_t0_max_cut](const Track& t){
            if (demfit_t0_min_cut <= -900.0f && demfit_t0_max_cut <= -900.0f) return true;
            return t.get_trkfit_time() > demfit_t0_min_cut && t.get_trkfit_time() < demfit_t0_max_cut;
        };
        if (cutName == "lh_tandip") return [tandip_min_cut, tandip_max_cut](const Track& t){
            if (tandip_min_cut <= -900.0f && tandip_max_cut <= -900.0f) return true;
            return t.get_loophelix_tanDip() > tandip_min_cut && t.get_loophelix_tanDip() < tandip_max_cut;
        };
        if (cutName == "lh_d0") return [lh_d0_min_cut, lh_d0_max_cut](const Track& t){
            return t.get_loophelix_d0() > lh_d0_min_cut && t.get_loophelix_d0() < lh_d0_max_cut;
        };
        if (cutName == "lh_maxr") return [lh_maxr_min_cut, lh_maxr_max_cut](const Track& t){
            if (lh_maxr_min_cut <= -900.0f && lh_maxr_max_cut <= -900.0f) return true;
            return t.get_loophelix_maxr() > lh_maxr_min_cut && t.get_loophelix_maxr() < lh_maxr_max_cut;
        };
        throw std::runtime_error("Unknown default cut: " + cutName);
    };

    auto makeTrackPredicate = [&](const std::string& cutName) -> TrackPredicate {
        const auto it = trk_cut_specs.find(cutName);
        if (it != trk_cut_specs.end()) return buildJsonPredicate(cutName, it->second, configuredCuts);
        return makeDefaultPredicate(cutName);
    };

    ROOT::RDF::RNode cutNode = *df_pass_multitrk_veto;
    std::string currentColumn = "tracksEvent_pass_multitrk_veto";

    for (const auto& cutName : trk_cut_order) {
        const std::string outColumn = "tracksEvent_pass_" + cutName;
        std::string label = "pass_" + cutName;
        const auto jsonIt = trk_cut_specs.find(cutName);
        if (jsonIt != trk_cut_specs.end() && jsonIt->second.contains("label") && jsonIt->second["label"].is_string()) {
            label = jsonIt->second["label"].get<std::string>();
        }
        const TrackPredicate predicate = makeTrackPredicate(cutName);

        cutNode = cutNode.Define(outColumn, [predicate](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, predicate);
        }, {"tracksEvent", currentColumn}).Filter([](const TrackIndices& indices){ return !indices.empty(); }, {outColumn}, {label});

        currentColumn = outColumn;
    }

    df_pass_trk_cuts = std::make_shared<ROOT::RDF::RNode>(cutNode);
    df_pass_trkpid = std::make_shared<ROOT::RDF::RNode>(*df_pass_trk_cuts);

    df_pass_crv = std::make_shared<ROOT::RDF::RNode>((*df_pass_trk_cuts).Define("tracksEvent_pass_crv", [](const TrackVector& allTracks, const TrackIndices& indices, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs) {
        if (crvcoincs.empty()) return indices;
        return filter_track_event_indices(allTracks, indices, [&crvcoincs](const Track& t){ return pass_sector_crv_time_cut_standard(crvcoincs, t.get_trkfit_time()); });
    }, {"tracksEvent", currentColumn, "crvcoincs"}).Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_crv"}, {"pass_crv_timing"}));

    df_pass_trk_cuts_coinc_cuts = std::make_shared<ROOT::RDF::RNode>(*df_pass_crv);

    /*
    df_pass_trk_cuts_coinc_time_cuts = std::make_shared<ROOT::RDF::RNode>((*df_pass_crv).Define("tracksEvent_pass_crv_start_end_time", [](const TrackIndices& indices, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float cutoff) {
        if (crvcoincs.empty()) return indices;
        if (!all_coinc_pass_crv_start_end_time_cut(crvcoincs, cutoff)) return TrackIndices{};
        return indices;
    }, {"tracksEvent_pass_crv", "crvcoincs", "coincidence_cut"}).Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_crv_start_end_time"}, {"pass_crv_start_end_time"}));
    */
    
    ROOT::RDF::RNode finalNode = *df_pass_crv;
    std::string finalColumn = "tracksEvent_pass_crv";
    auto addFinalStage = [&](const std::string& outColumn, const std::string& label, const TrackPredicate& predicate) {
        finalNode = finalNode.Define(outColumn, [predicate](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, predicate);
        }, {"tracksEvent", finalColumn}).Filter([](const TrackIndices& indices){ return !indices.empty(); }, {outColumn}, {label});
        finalColumn = outColumn;
    };

    //    addFinalStage("tracksEvent_pass_wide_momentum", "pass_widest_mom", [](const Track& t){ return t.get_trkfit_mom().R() > 85.0f; });
    addFinalStage("tracksEvent_pass_extended_momentum", "pass_ext_sig_mom", [](const Track& t){ const float p = t.get_trkfit_mom().R(); return p > 100.0f && p < 110.0f; });
    addFinalStage("tracksEvent_pass_t475", "pass_475_t0_1650", [](const Track& t){ return t.get_trkfit_time() > 475.0f && t.get_trkfit_time() < 1650.0f; });
    addFinalStage("tracksEvent_pass_t540", "pass_540_t0_1650", [](const Track& t){ return t.get_trkfit_time() > 540.0f && t.get_trkfit_time() < 1650.0f; });
    addFinalStage("tracksEvent_pass_t640", "pass_640_t0_1650", [](const Track& t){ return t.get_trkfit_time() > 640.0f && t.get_trkfit_time() < 1650.0f; });
    addFinalStage("tracksEvent_pass_signal_momentum", "pass_signal_mom", [](const Track& t){ const float p = t.get_trkfit_mom().R(); return p > 103.34f && p < 104.74f; });

    finalNode = finalNode.Filter([](const TrackIndices& indices){ return indices.size() == 1; }, {finalColumn}, {"exactly_one_track_after_all_cuts"});

    df_pass_one_track = std::make_shared<ROOT::RDF::RNode>(finalNode);
    df_pass_all_cuts = std::make_shared<ROOT::RDF::RNode>(finalNode);
    //df_pass_momR = std::make_shared<ROOT::RDF::RNode>(*df_pass_all_cuts);
    //df_pass_signal_momR = std::make_shared<ROOT::RDF::RNode>(*df_pass_all_cuts);

    df_var_defn = std::make_shared<ROOT::RDF::RNode>((*df_pass_all_cuts).Define("trackEvent0", [](const TrackVector& tracks, const TrackIndices& indices){ return tracks.at(indices.at(0)); }, {"tracksEvent", finalColumn})
        .Define("trkfit_mom_R", [](Track t){ return t.get_trkfit_mom().R(); }, {"trackEvent0"})
        .Define("trkfit_momerr", [](Track t){ return t.get_trkfit_momerr(); }, {"trackEvent0"})
        .Define("trkfit_time", [](Track t){ return t.get_trkfit_time(); }, {"trackEvent0"})
        .Define("mc_trkfit_mom_R", [](Track t){ return t.get_mc_trkfit_mom().R(); }, {"trackEvent0"})
	.Define("mc_trkfit_time", [](Track t){ return t.get_mc_trkfit_time(); }, {"trackEvent0"})   
	.Define("t0err", [](Track t){ return t.get_t0err(); }, {"trackEvent0"})
        .Define("nactive", [](Track t){ return t.get_nactive0(); }, {"trackEvent0"})
        .Define("nhits", [](Track t){ return t.get_nhits0(); }, {"trackEvent0"})
        .Define("nnullambig", [](Track t){ return t.get_trk_nnullambig0(); }, {"trackEvent0"})
        .Define("nmatactive", [](Track t){ return t.get_trk_nmatactive0(); }, {"trackEvent0"})
        .Define("lh_maxr", [](Track t){ return t.get_loophelix_maxr(); }, {"trackEvent0"})
        .Define("lh_d0", [](Track t){ return t.get_loophelix_d0(); }, {"trackEvent0"})
        .Define("lh_tandip", [](Track t){ return t.get_loophelix_tanDip(); }, {"trackEvent0"})
        .Define("trkquality", [](Track t){ return t.get_trkqual(); }, {"trackEvent0"})
        .Define("fitcon", [](Track t){ return t.get_trk_fitcon(); }, {"trackEvent0"})
        .Define("trk_status", [](Track t){ return t.get_trk_status(); }, {"trackEvent0"})
        .Define("trkpid_score", [](Track t){ return t.get_trkpid_score(); }, {"trackEvent0"})
        .Define("mc_p_entrance", [](Track t){ return t.get_mc_mom_entrance(); }, {"trackEvent0"})
        .Define("mc_p_exit", [](Track t){ return t.get_mc_mom_exit(); }, {"trackEvent0"})
        .Define("trk_p_entrance", [](Track t){ return t.get_trk_mom_entrance(); }, {"trackEvent0"})
        .Define("trk_p_center", [](Track t){ return t.get_trk_mom_center(); }, {"trackEvent0"})
        .Define("trk_p_exit", [](Track t){ return t.get_trk_mom_exit(); }, {"trackEvent0"})
        .Define("mc_p_difference", [](float a, float b){ return a - b; }, {"mc_p_entrance", "mc_p_exit"})
        .Define("momres", [](float a, float b){ return a - b; }, {"mc_p_entrance", "trk_p_entrance"})
        .Define("calo_E", [](Track t){ return t.get_calo_E(); }, {"trackEvent0"})
        .Define("calo_dt", [](Track t){ return t.get_calo_dt(); }, {"trackEvent0"})
        .Define("pdg_parent", [](Track t){ return t.get_sim_pdg_parent(); }, {"trackEvent0"})
        .Define("pdg_parent_mom", [](Track t){ return t.get_sim_pdg_parent_mom(); }, {"trackEvent0"})
        .Define("pdg_parent_x", [](Track t){ return t.get_sim_parent_x(); }, {"trackEvent0"})
        .Define("pdg_parent_y", [](Track t){ return t.get_sim_parent_y(); }, {"trackEvent0"})
        .Define("pdg_parent_z", [](Track t){ return t.get_sim_parent_z(); }, {"trackEvent0"})
        .Define("pdg_child", [](Track t){ return t.get_sim_pdg_child(); }, {"trackEvent0"})
        .Define("event_num", [](Track t){ return t.get_event_num(); }, {"trackEvent0"})
        .Define("event_subrun", [](Track t){ return t.get_event_subrun(); }, {"trackEvent0"})
        .Define("calo_E_over_tracker_p", [](float e, float p){ return p > 0.0f ? e / p : -1.0f; }, {"calo_E", "trkfit_mom_R"})
        .Define("frac_active_hits", [](int active, int hits){ return hits > 0 ? static_cast<float>(active) / hits : -1.0f; }, {"nactive", "nhits"})
        .Define("frac_hits_LHR_ambig", [](int ambig, int hits){ return hits > 0 ? static_cast<float>(ambig) / hits : -1.0f; }, {"nnullambig", "nhits"})
        .Define("frac_hits_nmatactive", [](int mat, int hits){ return hits > 0 ? static_cast<float>(mat) / hits : -1.0f; }, {"nmatactive", "nhits"})
        .Define("crvcoincs_reco", [](const std::vector<mu2e::CrvHitInfoReco>& c){ return c; }, {"crvcoincs"})
        .Define("crvcoincs_mc", [](const std::vector<mu2e::CrvHitInfoMC>& c){ return c; }, {"crvcoincsmc"})
        .Define("trigger_crvcoinc", [](const std::vector<mu2e::CrvHitInfoReco>& c, float t){ return c.empty() ? mu2e::CrvHitInfoReco{} : find_trigger_crvcoinc(c, t); }, {"crvcoincs", "trkfit_time"})
        .Define("min_dT", [](Track t, const std::vector<mu2e::CrvHitInfoReco>& c, float time){ return c.empty() ? -9999.0f : set_crv_min_dT(t, c, time); }, {"trackEvent0", "crvcoincs", "trkfit_time"})
        .Define("absolute_min_dT", [](Track t, const std::vector<mu2e::CrvHitInfoReco>& c, float time){ return c.empty() ? -9999.0f : set_crv_absolute_min_dT(t, c, time); }, {"trackEvent0", "crvcoincs", "trkfit_time"})
        .Define("sector_number", [](int s){ return s; }, {"crvsummarymc.sectorNumber"})
        .Define("cosmic_mom", [](Track t){ return t.get_sim_pdg_parent_mom(); }, {"trackEvent0"})
        .Define("NST", [](Track t){ return t.get_trk_nstup() + t.get_trk_nstdown(); }, {"trackEvent0"})
	.Define("st_boundary", [](Track t){ return t.get_st_boundary(); }, {"trackEvent0"})  
        .Define("NST_up", [](Track t){ return t.get_trk_nstup(); }, {"trackEvent0"})
        .Define("NST_down", [](Track t){ return t.get_trk_nstdown(); }, {"trackEvent0"})
        .Define("NIPA", [](Track t){ return t.get_trk_nipaup() + t.get_trk_nipadown(); }, {"trackEvent0"})
        .Define("NOPA", [](Track t){ return t.get_trk_opainter(); }, {"trackEvent0"})
        .Define("NST_mc", [](Track t){ return t.get_trkmc_nstup() + t.get_trkmc_nstdown(); }, {"trackEvent0"})
        .Define("NST_up_mc", [](Track t){ return t.get_trkmc_nstup(); }, {"trackEvent0"})
        .Define("NST_down_mc", [](Track t){ return t.get_trkmc_nstdown(); }, {"trackEvent0"})
        .Define("NIPA_mc", [](Track t){ return t.get_trkmc_nipaup() + t.get_trkmc_nipadown(); }, {"trackEvent0"})
        .Define("NOPA_mc", [](Track t){ return t.get_trkmc_opainter(); }, {"trackEvent0"})
        .Define("UpstreamMCZ", [](Track t){ return t.get_UpstreamMCZ(); }, {"trackEvent0"})
        .Define("UpstreamRecoZ", [](Track t){ return t.get_UpstreamRecoZ(); }, {"trackEvent0"})
        .Define("UpstreamTrackerOnlyMCZ", [](Track t){ return t.get_UpstreamTrackerOnlyMCZ(); }, {"trackEvent0"})
        .Define("UpstreamTrackerOnlyRecoZ", [](Track t){ return t.get_UpstreamTrackerOnlyRecoZ(); }, {"trackEvent0"})
        .Define("plane_pos_x", [](Track t){ return t.get_plane_pos_x(); }, {"trackEvent0"})
        .Define("plane_pos_y", [](Track t){ return t.get_plane_pos_y(); }, {"trackEvent0"})
        .Define("plane_pos_z", [](Track t){ return t.get_plane_pos_z(); }, {"trackEvent0"})
        .Define("plane_primary_x", [](Track t){ return t.get_plane_primary_x(); }, {"trackEvent0"})
        .Define("plane_primary_y", [](Track t){ return t.get_plane_primary_y(); }, {"trackEvent0"})
        .Define("plane_primary_z", [](Track t){ return t.get_plane_primary_z(); }, {"trackEvent0"})
        .Define("vetoed_coincs_sector", [](const std::vector<mu2e::CrvHitInfoReco>& c, float time){ return vetoed_coincidences_sector(c, time); }, {"crvcoincs", "trkfit_time"})
        .Define("vetoed_coincs_standard", [](const std::vector<mu2e::CrvHitInfoReco>& c, float time){ return vetoed_coincidences_standard(c, time); }, {"crvcoincs", "trkfit_time"})
						     .Define("size_vetoed",[](const std::vector<mu2e::CrvHitInfoReco>& c, float time){ return vetoed_coincidences_standard(c, time).size(); }, {"crvcoincs", "trkfit_time"})					     
        .Define("TSDA", [](Track t){ return t.get_trk_tsdainter(); }, {"trackEvent0"})
						     );
    
}

