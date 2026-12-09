/*
  EventWide2025.cc

  Event-level RDataFrame analysis pipeline.

  EventWide2025 is constructed by the analysis executable with an input
  RDataFrame node, a track type, and a selection name. The selection name
  selects ../cuts/<selection>.json relative to the process working directory.
  The public nodes declared in EventWide2025.hh let callers choose a cutflow
  endpoint or the final flattened analysis columns.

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
#include <limits>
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

// Map the variable names accepted by trk_cuts entries to TrackEvent values.
// Keep this list in sync with the JSON cut configurations.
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

// Apply one of the scalar comparison operators supported by trk_cuts.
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

// Convert one JSON track-cut specification into a predicate evaluated per
// candidate. A cut may use a literal or configured cut name; "between" uses
// strict bounds, and raw C++ expressions are intentionally unsupported here.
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

EventWide2025::EventWide2025(std::shared_ptr<ROOT::RDF::RNode> rootdf, std::string track_Type, std::string selection, bool hasTriggerBits) {
    gErrorIgnoreLevel = kError;
    df_root = rootdf;
    const bool hasTrackPid = df_root->HasColumn("trkpid.result");
    if (!hasTrackPid && !df_root->HasColumn("trkmcsim")) {
        throw std::runtime_error(
            "Input lacks both trkpid.result and trkmcsim: truth PID fallback is unavailable");
    }
    if (!hasTrackPid) {
        std::cerr << "Warning: trkpid.result is absent. PID-score cuts will use "
                  << "|pdg_child| == 11 from findTrackParent(); this is MC truth "
                  << "selection, not reconstructed PID. Output trkpid_score is NaN."
                  << std::endl;
    }

    // Sentinel values preserve the historical built-in cut behavior when a
    // selection file omits a setting. Several negative values mean "disabled".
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

    // Cut files are resolved from the caller's working directory, not from
    // this source file's location. Files may contain a selection-named object
    // or define the settings directly at the top level.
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

            // JSON predicates override built-in predicates by cut name;
            // trk_cut_order controls their evaluation order and Report labels.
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

    // Expose the loaded settings as constant columns so downstream RDataFrame
    // expressions can use the same configured values.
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
        .Define("trkpid_available", [hasTrackPid]{ return hasTrackPid; })
        .Define("coincidence_cut", [coincidence_cut]{ return coincidence_cut; }));

    // Keep the construction vector aligned with tracks without inventing scores.
    if (hasTrackPid) {
        df_cuts = std::make_shared<ROOT::RDF::RNode>(
            (*df_cuts).Alias("analysis_trkpid", "trkpid.result"));
    } else {
        df_cuts = std::make_shared<ROOT::RDF::RNode>(
            (*df_cuts).Define("analysis_trkpid",
                [](const ROOT::VecOps::RVec<Int_t>& status) {
                    return ROOT::VecOps::RVec<Float_t>(
                        status.size(), std::numeric_limits<Float_t>::quiet_NaN());
                }, {"trk.status"}));
    }

    // This raw-branch sanity node is available to callers, while df_event
    // independently builds the richer TrackEvent candidate collection.
    df_has_track =
    std::make_shared<ROOT::RDF::RNode>(
        (*df_cuts)
            .Filter(
                [](const ROOT::VecOps::RVec<Int_t>& trk_status) {
                    return !trk_status.empty();
                },
                {"trk.status"},
                {"has_raw_track"}));
    
    // Build candidates once per event. Subsequent cuts carry indices into this
    // vector, avoiding repeated TrackEvent copies while retaining cutflow rows.
    // makeTrackEvent builds a vector of valid per-track TrackEvent records for one event, combining reconstructed and Monte Carlo data while skipping candidates with missing or invalid inputs.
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
            const ROOT::VecOps::RVec<Float_t>& trkpid,
	    const ROOT::VecOps::RVec<Float_t>& plane_pos_x,
	    const ROOT::VecOps::RVec<Float_t>& plane_pos_y,
	    const ROOT::VecOps::RVec<Float_t>& plane_pos_z,
	    const ROOT::VecOps::RVec<Float_t>& plane_primary_x,
	    const ROOT::VecOps::RVec<Float_t>& plane_primary_y,
	    const ROOT::VecOps::RVec<Float_t>& plane_primary_z,
	    const ROOT::VecOps::RVec<Int_t>& plane_primary_pdgId,
	    const ROOT::VecOps::RVec<Float_t>& plane_primary_primaryE,
	    const ROOT::VecOps::RVec<Float_t>& plane_primary_KE
				  ) -> TrackVector {
                return makeTrackEvent(trkmcsim, trksegsmc, trkSegsInfo, loopHelixInfo,
                    nhits, nactive, trkqual, trk_status, event_num, event_run, event_subrun,
                    track_pdg, sectorNumber, track_fitcon, track_goodfit, track_nmatactive,
                    track_nnullambig, calo_edep, calo_dt, trkmc_nstup, trkmc_nstdown,
                    trkmc_nipaup, trkmc_nipadown, trk_nstup, trk_nstdown, trk_nipaup,
				      trk_nipadown, trk_opainter, trk_tsdainter, trkpid,
				      plane_pos_x, plane_pos_y, plane_pos_z, plane_primary_x, plane_primary_y, plane_primary_z,
				      plane_primary_pdgId, plane_primary_primaryE, plane_primary_KE
				      );
            },
            {"trkmcsim", "trksegsmc", "trksegs", "trksegpars_lh", "trk.nhits", "trk.nactive", "trkqual.result", "trk.status",
             "event", "run", "subrun", "trk.pdg", "crvsummarymc.sectorNumber", "trk.fitcon", "trk.goodfit",
             "trk.nmatactive", "trk.nnullambig", "trkcalohit.edep", "trkcalohit.dt", "trkmc.nstup", "trkmc.nstdown",
             "trkmc.nipaup", "trkmc.nipadown", "trk.nstup", "trk.nstdown", "trk.nipaup", "trk.nipadown", "trk.opainter",  "trk.tsdainter","analysis_trkpid","crvcoincsmcplane.pos.fCoordinates.fX","crvcoincsmcplane.pos.fCoordinates.fY","crvcoincsmcplane.pos.fCoordinates.fZ","crvcoincsmcplane.primary.fCoordinates.fX","crvcoincsmcplane.primary.fCoordinates.fY","crvcoincsmcplane.primary.fCoordinates.fZ","crvcoincsmcplane.primaryE","crvcoincsmcplane.primaryPdgId","crvcoincsmcplane.kineticEnergy"})
        .Define("tracksEvent_indices", [](const TrackVector& tracks){ return make_track_event_indices(tracks); }, {"tracksEvent"})
        .Filter([](const TrackVector& tracks){ return !tracks.empty(); }, {"tracksEvent"}, {"passConstruction"}));

    // Fixed event/track preselection. Each stage filters the surviving index
    // list and adds a named Filter so RDataFrame::Report() shows the cutflow.

    // requires track have a good fit status
    df_pass_goodfit_status = std::make_shared<ROOT::RDF::RNode>(( *df_event )
        .Define("tracksEvent_pass_goodfit_status", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t) {
                return is_good_track(t.get_trk_status(), t.get_trk_goodfit());
            });
        }, {"tracksEvent", "tracksEvent_indices"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_goodfit_status"}, {"pass_goodfit_and_status"}));

    // requires track fit passes through the entrance of the tracker
    df_pass_entrance = std::make_shared<ROOT::RDF::RNode>(( *df_pass_goodfit_status )
        .Define("tracksEvent_pass_entrance", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return t.get_pass_entrance() > 0; });
        }, {"tracksEvent", "tracksEvent_pass_goodfit_status"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_entrance"}, {"pass_entrance"}));

    // requires the track fit hypothesis is an e-, this can be changed for e+ or another analysis
    df_is_electron = std::make_shared<ROOT::RDF::RNode>(( *df_pass_entrance )
        .Define("tracksEvent_is_electron", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return std::abs(t.get_track_pdg()) == 11; });
        }, {"tracksEvent", "tracksEvent_pass_entrance"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_is_electron"}, {"pass_is_electron"}));

    //  It keeps only candidates with get_upstream() == 0, set when the front-segment momentum has pz > 0; pz <= 0 candidates fail (negative is upstream, zero is unknown). The event is retained only if at least one candidate remains.
    // df_pass_downstream uses the direction flag derived from the front segment’s pz only; it doesn’t inspect the middle or exit segment momentum for this criterion.
    df_pass_downstream = std::make_shared<ROOT::RDF::RNode>(( *df_is_electron )
        .Define("tracksEvent_pass_downstream", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return t.get_upstream() == 0; });
        }, {"tracksEvent", "tracksEvent_is_electron"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_downstream"}, {"pass_is_downstream"}));

    //  the prior node requires an electron (|PDG| == 11), this selects negatively charged electrons; the event continues only if at least one candidate remains.
    df_pass_charge = std::make_shared<ROOT::RDF::RNode>(( *df_pass_downstream )
        .Define("tracksEvent_pass_charge", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return t.get_charge() < 0; });
        }, {"tracksEvent", "tracksEvent_pass_downstream"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_charge"}, {"pass_charge"}));

    // trig_cpr_TrkDe_80m70p and trig_apr_TrkDe_80m70p are trigger bits indicating if the trigger was passed or not. cpt and apr indicate the algorithm used and De indicates this was for Downstream e-. 80 MeV/c was the threshold used for the muon and 70 MeV/c was used for p (?). The requirement is an OR of the two triggers. 

    if (hasTriggerBits) {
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
    }
    else
      {
	df_pass_trigger_bits = std::make_shared<ROOT::RDF::RNode>(*df_pass_charge);
      }

    
    // The upstream veto is track-level. In Defines.cc, compute_upstream_veto_per_track marks a downstream target track as vetoed if it finds a different good-quality, upstream-going track with a valid front-segment time such that:
    // target front time - upstream partner front time is between 40 and 110 ns, inclusive.
    // Direction comes from front-segment pz (positive = downstream, negative = upstream). The veto is computed across all tracks in the event; the upstream partner doesn’t have to pass the later electron/charge selections. df_pass_upstream_veto keeps the charge-selected candidates whose veto flag is positive, and drops the event if none remain. If the event lacks complete track-status/good-fit inputs, the helper currently defaults all candidates to passing.
    df_pass_upstream_veto = std::make_shared<ROOT::RDF::RNode>(( *df_pass_trigger_bits )
        .Define("tracksEvent_pass_upstream_veto", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return t.get_upstream_veto() > 0; });
        }, {"tracksEvent", "tracksEvent_pass_charge"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_upstream_veto"}, {"pass_upstream_veto"}));


    // The multitrack veto is computed per candidate in compute_no_multi_trk_veto_per_track. In this pipeline it’s enabled with a 150 ns threshold. A candidate is vetoed if there is another track in the same event that is a good-fit, downstream electron with a valid front-segment time, and the absolute time difference between their front segments is 150 ns or less. The partner search includes all tracks in the event, not just candidates that reached the veto node.
    //df_pass_multitrk_veto then keeps the candidates that pass the upstream-veto node and have this multitrack-veto flag set. An event is dropped if no candidates remain.
    df_pass_multitrk_veto = std::make_shared<ROOT::RDF::RNode>(( *df_pass_upstream_veto )
        .Define("tracksEvent_pass_multitrk_veto", [](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, [](const Track& t){ return t.get_no_multi_trk_veto() == 1; });
        }, {"tracksEvent", "tracksEvent_pass_upstream_veto"})
        .Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_multitrk_veto"}, {"pass_multitrk_veto"}));


  // Resolve named JSON operands (for example "trkqual_cut") against the same
  // values defined as columns above.
  const std::unordered_map<std::string, float> configuredCuts = {
        {"nactive_cut", nactive_cut}, {"demfit_t0_min_cut", demfit_t0_min_cut}, {"demfit_t0_max_cut", demfit_t0_max_cut},
        {"tandip_min_cut", tandip_min_cut}, {"tandip_max_cut", tandip_max_cut}, {"trkqual_cut", trkqual_cut},
        {"trkpid_cut", trkpid_cut}, {"t0err_cut", t0err_cut}, {"sig_mom_cut", sig_mom_cut}, {"ext_mom_cut", ext_mom_cut},
        {"upstream_cut", upstream_cut}, {"NST_cut", NST_cut}, {"st_boundary_cut", st_boundary_cut}, {"NOPA_cut", NOPA_cut},
        {"lh_maxr_min_cut", lh_maxr_min_cut}, {"lh_maxr_max_cut", lh_maxr_max_cut},
        {"lh_d0_min_cut", lh_d0_min_cut}, {"lh_d0_max_cut", lh_d0_max_cut},
        {"d0_cut", d0_cut}, {"coincidence_cut", coincidence_cut}
    };

  // makeDefaultPredicate(cutName) returns the built-in test function for a named track cut, using the thresholds loaded from the selection’s JSON file. The cut loop uses it only when that cut name has no custom entry in trk_cuts; otherwise, it builds the predicate from the JSON specification.
  // The defaults include lower bounds for track quality, PID score, active hits, and NST; upper bounds for t0err; and configured ranges for fit time, loop-helix tandip, d0, and maxr. NOPA and TSDA compare against configured values unless their cut is disabled by a negative sentinel. The predicate is applied to individual TrackEvents, while the surrounding RDataFrame stage carries forward only indices of candidates that pass.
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


    // Missing scores replace both the standard PID stage and custom score cuts
    // with truth-electron selection, irrespective of the score threshold.
    auto usesTruthPid = [&](const std::string& cutName) {
        if (hasTrackPid) return false;
        if (cutName == "trkpid_score") return true;
        const auto it = trk_cut_specs.find(cutName);
        return it != trk_cut_specs.end() &&
               it->second.contains("var") &&
               it->second["var"].is_string() &&
               it->second["var"].get<std::string>() == "trkpid_score";
    };

    auto makeTrackPredicate = [&](const std::string& cutName) -> TrackPredicate {
        if (usesTruthPid(cutName)) {
            return [](const Track& t) {
                return std::abs(t.get_sim_pdg_child()) == 11;
            };
        }
        const auto it = trk_cut_specs.find(cutName);
        if (it != trk_cut_specs.end()) return buildJsonPredicate(cutName, it->second, configuredCuts);
        return makeDefaultPredicate(cutName);
    };

    // Apply configurable candidate-level cuts in configured order. Each node
    // starts from the prior stage's surviving indices, preserving cumulative
    // selection and a separate Report() entry for every configured cut.
    ROOT::RDF::RNode cutNode = *df_pass_multitrk_veto;
    std::string currentColumn = "tracksEvent_pass_multitrk_veto";




    // This loop builds a sequential cutflow from the names in trk_cut_order. For each cut, it:
    // 1. Creates an output column name and a cutflow label, using the JSON label if provided.
    // 2. Gets that cut’s predicate via makeTrackPredicate (JSON-defined if present, otherwise the built-in default).
    // 3. Defines a new index column containing only the previously surviving tracks that pass the predicate.
    // 4. Filters out events whose surviving-index list is empty, then makes this new column the input to the next iteration.
    //The underlying TrackEvent vector stays unchanged; the loop carries forward indices into it. Because the stages are chained, each cut only sees candidates that passed all earlier cuts in the configured order.
    for (const auto& cutName : trk_cut_order) {
        const std::string outColumn = "tracksEvent_pass_" + cutName;
        std::string label = "pass_" + cutName;
        const auto jsonIt = trk_cut_specs.find(cutName);
        if (jsonIt != trk_cut_specs.end() && jsonIt->second.contains("label") && jsonIt->second["label"].is_string()) {
            label = jsonIt->second["label"].get<std::string>();
        }
        if (usesTruthPid(cutName)) {
            label = "pass_truth_electron_instead_of_" + cutName;
        }
        const TrackPredicate predicate = makeTrackPredicate(cutName);

        cutNode = cutNode.Define(outColumn, [predicate](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, predicate);
        }, {"tracksEvent", currentColumn}).Filter([](const TrackIndices& indices){ return !indices.empty(); }, {outColumn}, {label});

        currentColumn = outColumn;
    }

    // df_pass_trk_cuts is the RDataFrame node at the end of that configurable-cut loop. It contains only events with at least one candidate remaining after every cut in trk_cut_order, with the surviving candidate indices stored in the last tracksEvent_pass_<cutName> column. Events are also counted through each named filter in Report()’s cutflow. It does not yet apply the CRV timing stage or later fixed momentum/time windows.
    df_pass_trk_cuts = std::make_shared<ROOT::RDF::RNode>(cutNode);

    // this is a part of the track cuts, but it appears at the end so that if there are multiple tracks, we can ID the e-. A filter on only one track present is not yet applied.
    df_pass_trkpid = std::make_shared<ROOT::RDF::RNode>(*df_pass_trk_cuts);

    // Apply the standard CRV timing veto to each candidate; events without
    // reconstructed CRV coincidences keep their current candidate indices.
    df_pass_crv = std::make_shared<ROOT::RDF::RNode>((*df_pass_trk_cuts).Define("tracksEvent_pass_crv", [](const TrackVector& allTracks, const TrackIndices& indices, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs) {
        if (crvcoincs.empty()) return indices;
        return filter_track_event_indices(allTracks, indices, [&crvcoincs](const Track& t){ return pass_sector_crv_time_cut_standard(crvcoincs, t.get_trkfit_time()); });
    }, {"tracksEvent", currentColumn, "crvcoincs"}).Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_crv"}, {"pass_crv_timing"}));

    // can ignore this, run with "none". This is if you want to cut on the crvcoinc.timeStart or place quality cuts on things like crvcoinc.PEs or crvcoinc.nHits or crvcoincs.PEs/crvcoinc.nHits, etc. 
    df_pass_trk_cuts_coinc_cuts = std::make_shared<ROOT::RDF::RNode>(*df_pass_crv);

    /*
    df_pass_trk_cuts_coinc_time_cuts = std::make_shared<ROOT::RDF::RNode>((*df_pass_crv).Define("tracksEvent_pass_crv_start_end_time", [](const TrackIndices& indices, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float cutoff) {
        if (crvcoincs.empty()) return indices;
        if (!all_coinc_pass_crv_start_end_time_cut(crvcoincs, cutoff)) return TrackIndices{};
        return indices;
    }, {"tracksEvent_pass_crv", "crvcoincs", "coincidence_cut"}).Filter([](const TrackIndices& indices){ return !indices.empty(); }, {"tracksEvent_pass_crv_start_end_time"}, {"pass_crv_start_end_time"}));
    */
    
    // These fixed time and momentum windows follow the configurable cuts for
    // every selection; their strict bounds and order are part of the cutflow.
    ROOT::RDF::RNode finalNode = *df_pass_trk_cuts; // pass_crv
    std::string finalColumn = currentColumn; // pass_crv
    auto addFinalStage = [&](const std::string& outColumn, const std::string& label, const TrackPredicate& predicate) {
        finalNode = finalNode.Define(outColumn, [predicate](const TrackVector& allTracks, const TrackIndices& indices) {
            return filter_track_event_indices(allTracks, indices, predicate);
        }, {"tracksEvent", finalColumn}).Filter([](const TrackIndices& indices){ return !indices.empty(); }, {outColumn}, {label});
        finalColumn = outColumn;
    };

    // the first was when we considered a wider range of 85 - 200 MeV/c or 85 + MeV/c
    addFinalStage("tracksEvent_pass_wide_momentum", "pass_widest_mom", [](const Track& t){ return t.get_trkfit_mom().R() > 85.0f; }); 
    //addFinalStage("tracksEvent_pass_extended_momentum", "pass_ext_sig_mom", [](const Track& t){ const float p = t.get_trkfit_mom().R(); return p > 100.0f && p < 110.0f; });
    addFinalStage("tracksEvent_pass_t475", "pass_475_t0_1650", [](const Track& t){ return t.get_trkfit_time() > 475.0f && t.get_trkfit_time() < 1650.0f; });
    //addFinalStage("tracksEvent_pass_t540", "pass_540_t0_1650", [](const Track& t){ return t.get_trkfit_time() > 540.0f && t.get_trkfit_time() < 1650.0f; });
    //addFinalStage("tracksEvent_pass_t640", "pass_640_t0_1650", [](const Track& t){ return t.get_trkfit_time() > 640.0f && t.get_trkfit_time() < 1650.0f; });
    //addFinalStage("tracksEvent_pass_signal_momentum", "pass_signal_mom", [](const Track& t){ const float p = t.get_trkfit_mom().R(); return p > 103.34f && p < 104.74f; });

    // Do not impose uniqueness earlier: overlapping candidates remain visible
    // to the preceding cutflow. Downstream trackEvent0 is safe only afterward.
    finalNode = finalNode.Filter([](const TrackIndices& indices){ return indices.size() == 1; }, {finalColumn}, {"exactly_one_track_after_all_cuts"});

    df_pass_one_track = std::make_shared<ROOT::RDF::RNode>(finalNode);
    df_pass_all_cuts = std::make_shared<ROOT::RDF::RNode>(finalNode);
    //df_pass_momR = std::make_shared<ROOT::RDF::RNode>(*df_pass_all_cuts);
    //df_pass_signal_momR = std::make_shared<ROOT::RDF::RNode>(*df_pass_all_cuts);

    // Flatten the unique surviving candidate into scalar/derived columns for
    // Snapshot and downstream analysis. Ratios use -1 for a missing denominator;
    // min_dT and absolute_min_dT use -9999 when there are no CRV hits.
    df_var_defn = std::make_shared<ROOT::RDF::RNode>((*df_pass_all_cuts).Define("trackEvent0", [](const TrackVector& tracks, const TrackIndices& indices){ return tracks.at(indices.at(0)); }, {"tracksEvent", finalColumn})
        .Define("trkfit_mom_R", [](Track t){ return t.get_trkfit_mom().R(); }, {"trackEvent0"})
        .Define("trkfit_momerr", [](Track t){ return t.get_trkfit_momerr(); }, {"trackEvent0"})
        .Define("trkfit_time", [](Track t){ return t.get_trkfit_time(); }, {"trackEvent0"})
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
        .Define("plane_valid", [](float x, float y, float z) {
	  return std::isfinite(x) &&
	    std::isfinite(y) &&
	    std::isfinite(z);
	}, {"plane_pos_x", "plane_pos_y", "plane_pos_z"})
	.Define("plane_primary_x", [](Track t){ return t.get_plane_primary_x(); }, {"trackEvent0"})
        .Define("plane_primary_y", [](Track t){ return t.get_plane_primary_y(); }, {"trackEvent0"})
        .Define("plane_primary_z", [](Track t){ return t.get_plane_primary_z(); }, {"trackEvent0"})
        .Define("plane_primary_pdgId", [](Track t){ return t.get_plane_pdgId(); }, {"trackEvent0"})
        .Define("plane_primary_primaryE", [](Track t){ return t.get_plane_primaryE(); }, {"trackEvent0"})
        .Define("plane_primary_KE", [](Track t){ return t.get_plane_KE(); }, {"trackEvent0"})
	.Define("vetoed_coincs_sector", [](const std::vector<mu2e::CrvHitInfoReco>& c, float time){ return vetoed_coincidences_sector(c, time); }, {"crvcoincs", "trkfit_time"})
        .Define("vetoed_coincs_standard", [](const std::vector<mu2e::CrvHitInfoReco>& c, float time){ return vetoed_coincidences_standard(c, time); }, {"crvcoincs", "trkfit_time"})
						     .Define("size_vetoed",[](const std::vector<mu2e::CrvHitInfoReco>& c, float time){ return vetoed_coincidences_standard(c, time).size(); }, {"crvcoincs", "trkfit_time"})					     
        .Define("TSDA", [](Track t){ return t.get_trk_tsdainter(); }, {"trackEvent0"})
						     );
    
}
