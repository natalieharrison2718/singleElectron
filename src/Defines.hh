#ifndef DEFINES_HH
#define DEFINES_HH

/*
  Defines.hh

  Purpose:
    Declarations of utility functions used by the singleElectron analysis pipeline,
    including construction of TrackEvent objects from per-track and MC inputs and
    simple filter helpers.

  Author: Natalie Harrison
  Date: 2025-12-01
*/

#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <optional>
#include <unordered_map>
#include <iomanip>
#include <fstream>
#include <iostream>
#include <ROOT/RVec.hxx>
#include <TLorentzVector.h>
#include "MCRelationship.hh"
#include "RootVectors.hh"
#include "TrackEvent.hh"
#include "TH1F.h"
#include "TEfficiency.h"
#pragma once
#include <vector>
#include <limits>

enum class TrackDirection {
    Downstream,
    Upstream,
    Unknown
};



static inline bool is_upstream_python_like_mid(const std::vector<mu2e::TrkSegInfo>& trkSegInfo)
{
    for (const auto& seg : trkSegInfo) {
        if (seg.sid != 0) continue;
        if (seg.mom.Z() < 0.0f) {
            return true;
        }
    }
    return false;
}

static inline bool is_downstream_python_like(const std::vector<mu2e::TrkSegInfo>& trkSegInfo)
{
    // =========================================================================
    // Python-to-C++ Alignment for is_downstream
    // =========================================================================
    // 
    // PYTHON LOGIC (from analyze.py):
    //   Return True if ANY segment at TT_Front has pz > 0
    //   (Checking all segments, not just earliest)
    //
    // C++ EQUIVALENT:
    //   1. Iterate through all segments in trkSegInfo
    //   2. Filter to sid == 0 (TT_Front only)
    //   3. Return true if ANY segment has pz > 0 (no time filtering)
    //   4. Return false if no TT_Front segments found
    // =========================================================================
    
    for (const auto& seg : trkSegInfo) {
        // FILTER: Only consider segments at TT_Front (sid == 0)
        if (seg.sid != 0) continue;
        
        // RETURN: True if ANY segment at TT_Front has pz > 0
        if (seg.mom.Z() > 0.0f) {
            return true;
        }
    }

    // No TT_Front segments, or all have pz <= 0
    return false;
}


static inline TrackDirection classify_track_direction_tt_front_earliest(
    const std::vector<mu2e::TrkSegInfo>& trkSegInfo)
{
    bool found_front = false;
    float tmin = std::numeric_limits<float>::infinity();
    float pz_at_tmin = 0.0f;

    for (const auto& seg : trkSegInfo) {
        if (seg.sid != 0) continue; // TT_Front only
        if (!found_front || seg.time < tmin) {
            found_front = true;
            tmin = seg.time;
            pz_at_tmin = seg.mom.Z();
        }
    }

    if (!found_front) return TrackDirection::Unknown;
    if (pz_at_tmin > 0.0f) return TrackDirection::Downstream;
    if (pz_at_tmin < 0.0f) return TrackDirection::Upstream;
    return TrackDirection::Unknown; // pz == 0
}

static inline bool is_downstream_tt_front_earliest(
    const std::vector<mu2e::TrkSegInfo>& trkSegInfo)
{
    return classify_track_direction_tt_front_earliest(trkSegInfo) == TrackDirection::Downstream;
}

static inline bool is_upstream_tt_front_earliest(
    const std::vector<mu2e::TrkSegInfo>& trkSegInfo)
{
    return classify_track_direction_tt_front_earliest(trkSegInfo) == TrackDirection::Upstream;
}


// Returns earliest TT_Front time; NaN if none
static inline float earliest_tt_front_time(const std::vector<mu2e::TrkSegInfo>& segs)
{
    bool found = false;
    float tmin = std::numeric_limits<float>::infinity();
    for (const auto& s : segs) {
        if (s.sid != 0) continue; // TT_Front only
        if (!found || s.time < tmin) {
            found = true;
            tmin = s.time;
        }
    }
    return found ? tmin : std::numeric_limits<float>::quiet_NaN();
}


static inline std::vector<bool> compute_no_multi_trk_veto_per_track(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& track_pdg,         // FitPDG equivalent
    const ROOT::VecOps::RVec<Int_t>& trk_status,        // IsGood part 1
    const ROOT::VecOps::RVec<Float_t>& track_goodfit,   // IsGood part 2 (!=0)
    bool is_minus_sign_analysis = true,                 // match your pipeline behavior
    float dt_threshold_ns = 150.0f)
{
    const size_t n = trkSegsInfo.size();
    std::vector<bool> pass(n, true);

    // Match your existing policy: no multi-track veto in plus mode
    if (!is_minus_sign_analysis) return pass;

    if (track_pdg.size() < n || trk_status.size() < n || track_goodfit.size() < n) {
        return pass; // safe fallback
    }

    std::vector<TrackDirection> dir(n, TrackDirection::Unknown);
    std::vector<float> tfront(n, std::numeric_limits<float>::quiet_NaN());
    std::vector<bool> is_good(n, false);
    std::vector<bool> alt_ele(n, false); // abs(FitPDG)==11 && PZFront()>0

    for (size_t i = 0; i < n; ++i) {
        dir[i] = classify_track_direction_tt_front_earliest(trkSegsInfo[i]);
        tfront[i] = earliest_tt_front_time(trkSegsInfo[i]);
        const bool valid_time = std::isfinite(tfront[i]);

        is_good[i] = (trk_status[i] >= 0) && (track_goodfit[i] != 0.0f) && valid_time;
        alt_ele[i] = (std::abs(track_pdg[i]) == 11) && (dir[i] == TrackDirection::Downstream);
    }

    for (size_t itrk = 0; itrk < n; ++itrk) {
        // If main track itself is not "good", leave as pass (same practical behavior as skipping)
        if (!is_good[itrk]) {
            pass[itrk] = true;
            continue;
        }

        bool multi_trk = true;

        for (size_t i = 0; i < n; ++i) {
            if (i == itrk) continue;          // skip self
            if (!is_good[i]) continue;        // alt_trk->IsGood()

            // other_hel is disabled in your reference snippet: false && ...
            // so only alt_ele branch applies
            if (alt_ele[i]) {
                const float dt = tfront[itrk] - tfront[i];
                multi_trk &= (std::fabs(dt) > dt_threshold_ns);
                if (!multi_trk) break; // early exit once vetoed
            }
        }

        pass[itrk] = multi_trk; // true = pass, false = veto
    }

    return pass;
}

std::vector<bool> compute_upstream_veto_per_track(
    const std::vector<std::vector<mu2e::TrkSegInfo>>& trkSegsInfo,
    const ROOT::VecOps::RVec<Int_t>& trk_status,
    const ROOT::VecOps::RVec<Int_t>& track_goodfit,
    float dt_min_ns,
    float dt_max_ns);

// Define the DEBUG_MODE macro only if you want debug statements enabled
#define DEBUG_MODE

#ifdef DEBUG_MODE
    #define DEBUG(msg) std::cerr << "[DEBUG] " << msg << std::endl
#else
    #define DEBUG(msg)
#endif

// Forward declarations for mu2e types used in signatures.
namespace mu2e {
  struct SimInfo;
  struct SurfaceStepInfo;
  struct TrkSegInfo;
  struct LoopHelixInfo;
  struct CrvHitInfoReco;
  struct CrvHitInfoMC;
  class TrackEvent;
}

// ---------------------------------------------------------------------------
// SectorBox: lightweight rectangular-volume descriptor (Mu2e frame)
// ---------------------------------------------------------------------------
#include "SectorModuleBoundaries_2.hh"

struct SectorBox {
    std::string name;       // human-readable label, e.g. "R1", "T3"
    int         sectorType; // matches CrvHitInfoReco::sectorType
    float xmin, xmax;
    float ymin, ymax;
    float zmin, zmax;

    // tol adds a symmetric margin on every face to catch hits that land just
    // outside the nominal bar boundary (scintillator edge effects, etc.)
    // Tune tol to the smallest value that gives exactly 1 match across your data.
    bool contains(float x, float y, float z, float tol = 500.0f) const {
        return x > xmin - tol && x < xmax + tol
            && y > ymin - tol && y < ymax + tol
            && z > zmin - tol && z < zmax + tol;
    }
};

// ---------------------------------------------------------------------------
// ModuleBox: lightweight rectangular-volume descriptor for modules (Mu2e frame)
// ---------------------------------------------------------------------------
struct ModuleBox {
    int   index;        // 0-85
    int   sectorType;   // matches CrvHitInfoReco::sectorType
    float xmin, xmax;
    float ymin, ymax;
    float zmin, zmax;

    bool contains(float x, float y, float z, float tol = 500.0f) const {
        return x > xmin - tol && x < xmax + tol
            && y > ymin - tol && y < ymax + tol
            && z > zmin - tol && z < zmax + tol;
    }
};

// ---------------------------------------------------------------------------
// buildSectorTable — call ONCE before your event loop
// Boundaries are in the Mu2e frame; pass raw MC coordinates to the lookup
// functions with no coordinate transform.
// ---------------------------------------------------------------------------
inline std::vector<SectorBox> buildSectorTable() {
    using namespace SectorBoundary;
    return {
        // ---- R sectors (sectorType = 1) ----
        { "R1", 1, S0_xmin(),  S0_xmax(),  S0_ymin(),  S0_ymax(),  S0_zmin(),  S0_zmax()  },
        { "R2", 1, S1_xmin(),  S1_xmax(),  S1_ymin(),  S1_ymax(),  S1_zmin(),  S1_zmax()  },
        { "R3", 1, S2_xmin(),  S2_xmax(),  S2_ymin(),  S2_ymax(),  S2_zmin(),  S2_zmax()  },
        { "R4", 1, S3_xmin(),  S3_xmax(),  S3_ymin(),  S3_ymax(),  S3_zmin(),  S3_zmax()  },
        { "R5", 1, S4_xmin(),  S4_xmax(),  S4_ymin(),  S4_ymax(),  S4_zmin(),  S4_zmax()  },
        { "R6", 1, S5_xmin(),  S5_xmax(),  S5_ymin(),  S5_ymax(),  S5_zmin(),  S5_zmax()  },
        // ---- L sectors (sectorType = 2) ----
        { "L1", 2, S6_xmin(),  S6_xmax(),  S6_ymin(),  S6_ymax(),  S6_zmin(),  S6_zmax()  },
        { "L2", 2, S7_xmin(),  S7_xmax(),  S7_ymin(),  S7_ymax(),  S7_zmin(),  S7_zmax()  },
        { "L3", 2, S8_xmin(),  S8_xmax(),  S8_ymin(),  S8_ymax(),  S8_zmin(),  S8_zmax()  },
        // ---- T sectors (sectorType = 3) ----
        { "T1", 3, S9_xmin(),  S9_xmax(),  S9_ymin(),  S9_ymax(),  S9_zmin(),  S9_zmax()  },
        { "T2", 3, S10_xmin(), S10_xmax(), S10_ymin(), S10_ymax(), S10_zmin(), S10_zmax() },
        { "T3", 3, S11_xmin(), S11_xmax(), S11_ymin(), S11_ymax(), S11_zmin(), S11_zmax() },
        { "T4", 3, S12_xmin(), S12_xmax(), S12_ymin(), S12_ymax(), S12_zmin(), S12_zmax() },
        { "T5", 3, S13_xmin(), S13_xmax(), S13_ymin(), S13_ymax(), S13_zmin(), S13_zmax() },
        // ---- E sectors (sectorType = 4) ----
        { "E1", 4, S14_xmin(), S14_xmax(), S14_ymin(), S14_ymax(), S14_zmin(), S14_zmax() },
        { "E2", 4, S15_xmin(), S15_xmax(), S15_ymin(), S15_ymax(), S15_zmin(), S15_zmax() },
        // ---- U sector (sectorType = 5) ----
        { "U1", 5, S16_xmin(), S16_xmax(), S16_ymin(), S16_ymax(), S16_zmin(), S16_zmax() },
        // ---- D sectors (sectorType = 6) ----
        { "D1", 6, S17_xmin(), S17_xmax(), S17_ymin(), S17_ymax(), S17_zmin(), S17_zmax() },
        { "D2", 6, S18_xmin(), S18_xmax(), S18_ymin(), S18_ymax(), S18_zmin(), S18_zmax() },
        { "D3", 6, S19_xmin(), S19_xmax(), S19_ymin(), S19_ymax(), S19_zmin(), S19_zmax() },
        { "D4", 6, S20_xmin(), S20_xmax(), S20_ymin(), S20_ymax(), S20_zmin(), S20_zmax() },
        // ---- C sectors (sectorType = 9) ----
        { "C1", 9, S21_xmin(), S21_xmax(), S21_ymin(), S21_ymax(), S21_zmin(), S21_zmax() },
        { "C2", 9, S22_xmin(), S22_xmax(), S22_ymin(), S22_ymax(), S22_zmin(), S22_zmax() },
        { "C3", 9, S23_xmin(), S23_xmax(), S23_ymin(), S23_ymax(), S23_zmin(), S23_zmax() },
        { "C4", 9, S24_xmin(), S24_xmax(), S24_ymin(), S24_ymax(), S24_zmin(), S24_zmax() },
    };
}

// ---------------------------------------------------------------------------
// buildModuleTable — call ONCE before your event loop
// ---------------------------------------------------------------------------
inline std::vector<ModuleBox> buildModuleTable() {
    using namespace ModuleBoundary;
    return {
        // ---- R modules (sectorType = 1): M0-M25 ----
        {  0, 1,  M0_xmin(),  M0_xmax(),  M0_ymin(),  M0_ymax(),  M0_zmin(),  M0_zmax() },
        {  1, 1,  M1_xmin(),  M1_xmax(),  M1_ymin(),  M1_ymax(),  M1_zmin(),  M1_zmax() },
        {  2, 1,  M2_xmin(),  M2_xmax(),  M2_ymin(),  M2_ymax(),  M2_zmin(),  M2_zmax() },
        {  3, 1,  M3_xmin(),  M3_xmax(),  M3_ymin(),  M3_ymax(),  M3_zmin(),  M3_zmax() },
        {  4, 1,  M4_xmin(),  M4_xmax(),  M4_ymin(),  M4_ymax(),  M4_zmin(),  M4_zmax() },
        {  5, 1,  M5_xmin(),  M5_xmax(),  M5_ymin(),  M5_ymax(),  M5_zmin(),  M5_zmax() },
        {  6, 1,  M6_xmin(),  M6_xmax(),  M6_ymin(),  M6_ymax(),  M6_zmin(),  M6_zmax() },
        {  7, 1,  M7_xmin(),  M7_xmax(),  M7_ymin(),  M7_ymax(),  M7_zmin(),  M7_zmax() },
        {  8, 1,  M8_xmin(),  M8_xmax(),  M8_ymin(),  M8_ymax(),  M8_zmin(),  M8_zmax() },
        {  9, 1,  M9_xmin(),  M9_xmax(),  M9_ymin(),  M9_ymax(),  M9_zmin(),  M9_zmax() },
        { 10, 1, M10_xmin(), M10_xmax(), M10_ymin(), M10_ymax(), M10_zmin(), M10_zmax() },
        { 11, 1, M11_xmin(), M11_xmax(), M11_ymin(), M11_ymax(), M11_zmin(), M11_zmax() },
        { 12, 1, M12_xmin(), M12_xmax(), M12_ymin(), M12_ymax(), M12_zmin(), M12_zmax() },
        { 13, 1, M13_xmin(), M13_xmax(), M13_ymin(), M13_ymax(), M13_zmin(), M13_zmax() },
        { 14, 1, M14_xmin(), M14_xmax(), M14_ymin(), M14_ymax(), M14_zmin(), M14_zmax() },
        { 15, 1, M15_xmin(), M15_xmax(), M15_ymin(), M15_ymax(), M15_zmin(), M15_zmax() },
        { 16, 1, M16_xmin(), M16_xmax(), M16_ymin(), M16_ymax(), M16_zmin(), M16_zmax() },
        { 17, 1, M17_xmin(), M17_xmax(), M17_ymin(), M17_ymax(), M17_zmin(), M17_zmax() },
        { 18, 1, M18_xmin(), M18_xmax(), M18_ymin(), M18_ymax(), M18_zmin(), M18_zmax() },
        { 19, 1, M19_xmin(), M19_xmax(), M19_ymin(), M19_ymax(), M19_zmin(), M19_zmax() },
        { 20, 1, M20_xmin(), M20_xmax(), M20_ymin(), M20_ymax(), M20_zmin(), M20_zmax() },
        { 21, 1, M21_xmin(), M21_xmax(), M21_ymin(), M21_ymax(), M21_zmin(), M21_zmax() },
        { 22, 1, M22_xmin(), M22_xmax(), M22_ymin(), M22_ymax(), M22_zmin(), M22_zmax() },
        { 23, 1, M23_xmin(), M23_xmax(), M23_ymin(), M23_ymax(), M23_zmin(), M23_zmax() },
        { 24, 1, M24_xmin(), M24_xmax(), M24_ymin(), M24_ymax(), M24_zmin(), M24_zmax() },
        { 25, 1, M25_xmin(), M25_xmax(), M25_ymin(), M25_ymax(), M25_zmin(), M25_zmax() },
        // ---- L modules (sectorType = 2): M26-M44 ----
        { 26, 2, M26_xmin(), M26_xmax(), M26_ymin(), M26_ymax(), M26_zmin(), M26_zmax() },
        { 27, 2, M27_xmin(), M27_xmax(), M27_ymin(), M27_ymax(), M27_zmin(), M27_zmax() },
        { 28, 2, M28_xmin(), M28_xmax(), M28_ymin(), M28_ymax(), M28_zmin(), M28_zmax() },
        { 29, 2, M29_xmin(), M29_xmax(), M29_ymin(), M29_ymax(), M29_zmin(), M29_zmax() },
        { 30, 2, M30_xmin(), M30_xmax(), M30_ymin(), M30_ymax(), M30_zmin(), M30_zmax() },
        { 31, 2, M31_xmin(), M31_xmax(), M31_ymin(), M31_ymax(), M31_zmin(), M31_zmax() },
        { 32, 2, M32_xmin(), M32_xmax(), M32_ymin(), M32_ymax(), M32_zmin(), M32_zmax() },
        { 33, 2, M33_xmin(), M33_xmax(), M33_ymin(), M33_ymax(), M33_zmin(), M33_zmax() },
        { 34, 2, M34_xmin(), M34_xmax(), M34_ymin(), M34_ymax(), M34_zmin(), M34_zmax() },
        { 35, 2, M35_xmin(), M35_xmax(), M35_ymin(), M35_ymax(), M35_zmin(), M35_zmax() },
        { 36, 2, M36_xmin(), M36_xmax(), M36_ymin(), M36_ymax(), M36_zmin(), M36_zmax() },
        { 37, 2, M37_xmin(), M37_xmax(), M37_ymin(), M37_ymax(), M37_zmin(), M37_zmax() },
        { 38, 2, M38_xmin(), M38_xmax(), M38_ymin(), M38_ymax(), M38_zmin(), M38_zmax() },
        { 39, 2, M39_xmin(), M39_xmax(), M39_ymin(), M39_ymax(), M39_zmin(), M39_zmax() },
        { 40, 2, M40_xmin(), M40_xmax(), M40_ymin(), M40_ymax(), M40_zmin(), M40_zmax() },
        { 41, 2, M41_xmin(), M41_xmax(), M41_ymin(), M41_ymax(), M41_zmin(), M41_zmax() },
        { 42, 2, M42_xmin(), M42_xmax(), M42_ymin(), M42_ymax(), M42_zmin(), M42_zmax() },
        { 43, 2, M43_xmin(), M43_xmax(), M43_ymin(), M43_ymax(), M43_zmin(), M43_zmax() },
        { 44, 2, M44_xmin(), M44_xmax(), M44_ymin(), M44_ymax(), M44_zmin(), M44_zmax() },
        // ---- T modules (sectorType = 3): M45-M69 ----
        { 45, 3, M45_xmin(), M45_xmax(), M45_ymin(), M45_ymax(), M45_zmin(), M45_zmax() },
        { 46, 3, M46_xmin(), M46_xmax(), M46_ymin(), M46_ymax(), M46_zmin(), M46_zmax() },
        { 47, 3, M47_xmin(), M47_xmax(), M47_ymin(), M47_ymax(), M47_zmin(), M47_zmax() },
        { 48, 3, M48_xmin(), M48_xmax(), M48_ymin(), M48_ymax(), M48_zmin(), M48_zmax() },
        { 49, 3, M49_xmin(), M49_xmax(), M49_ymin(), M49_ymax(), M49_zmin(), M49_zmax() },
        { 50, 3, M50_xmin(), M50_xmax(), M50_ymin(), M50_ymax(), M50_zmin(), M50_zmax() },
        { 51, 3, M51_xmin(), M51_xmax(), M51_ymin(), M51_ymax(), M51_zmin(), M51_zmax() },
        { 52, 3, M52_xmin(), M52_xmax(), M52_ymin(), M52_ymax(), M52_zmin(), M52_zmax() },
        { 53, 3, M53_xmin(), M53_xmax(), M53_ymin(), M53_ymax(), M53_zmin(), M53_zmax() },
        { 54, 3, M54_xmin(), M54_xmax(), M54_ymin(), M54_ymax(), M54_zmin(), M54_zmax() },
        { 55, 3, M55_xmin(), M55_xmax(), M55_ymin(), M55_ymax(), M55_zmin(), M55_zmax() },
        { 56, 3, M56_xmin(), M56_xmax(), M56_ymin(), M56_ymax(), M56_zmin(), M56_zmax() },
        { 57, 3, M57_xmin(), M57_xmax(), M57_ymin(), M57_ymax(), M57_zmin(), M57_zmax() },
        { 58, 3, M58_xmin(), M58_xmax(), M58_ymin(), M58_ymax(), M58_zmin(), M58_zmax() },
        { 59, 3, M59_xmin(), M59_xmax(), M59_ymin(), M59_ymax(), M59_zmin(), M59_zmax() },
        { 60, 3, M60_xmin(), M60_xmax(), M60_ymin(), M60_ymax(), M60_zmin(), M60_zmax() },
        { 61, 3, M61_xmin(), M61_xmax(), M61_ymin(), M61_ymax(), M61_zmin(), M61_zmax() },
        { 62, 3, M62_xmin(), M62_xmax(), M62_ymin(), M62_ymax(), M62_zmin(), M62_zmax() },
        { 63, 3, M63_xmin(), M63_xmax(), M63_ymin(), M63_ymax(), M63_zmin(), M63_zmax() },
        { 64, 3, M64_xmin(), M64_xmax(), M64_ymin(), M64_ymax(), M64_zmin(), M64_zmax() },
        { 65, 3, M65_xmin(), M65_xmax(), M65_ymin(), M65_ymax(), M65_zmin(), M65_zmax() },
        { 66, 3, M66_xmin(), M66_xmax(), M66_ymin(), M66_ymax(), M66_zmin(), M66_zmax() },
        { 67, 3, M67_xmin(), M67_xmax(), M67_ymin(), M67_ymax(), M67_zmin(), M67_zmax() },
        { 68, 3, M68_xmin(), M68_xmax(), M68_ymin(), M68_ymax(), M68_zmin(), M68_zmax() },
        { 69, 3, M69_xmin(), M69_xmax(), M69_ymin(), M69_ymax(), M69_zmin(), M69_zmax() },
        // ---- E modules (sectorType = 4): M70-M71 ----
        { 70, 4, M70_xmin(), M70_xmax(), M70_ymin(), M70_ymax(), M70_zmin(), M70_zmax() },
        { 71, 4, M71_xmin(), M71_xmax(), M71_ymin(), M71_ymax(), M71_zmin(), M71_zmax() },
        // ---- U modules (sectorType = 5): M72-M75 ----
        { 72, 5, M72_xmin(), M72_xmax(), M72_ymin(), M72_ymax(), M72_zmin(), M72_zmax() },
        { 73, 5, M73_xmin(), M73_xmax(), M73_ymin(), M73_ymax(), M73_zmin(), M73_zmax() },
        { 74, 5, M74_xmin(), M74_xmax(), M74_ymin(), M74_ymax(), M74_zmin(), M74_zmax() },
        { 75, 5, M75_xmin(), M75_xmax(), M75_ymin(), M75_ymax(), M75_zmin(), M75_zmax() },
        // ---- D modules (sectorType = 6): M76-M81 ----
        { 76, 6, M76_xmin(), M76_xmax(), M76_ymin(), M76_ymax(), M76_zmin(), M76_zmax() },
        { 77, 6, M77_xmin(), M77_xmax(), M77_ymin(), M77_ymax(), M77_zmin(), M77_zmax() },
        { 78, 6, M78_xmin(), M78_xmax(), M78_ymin(), M78_ymax(), M78_zmin(), M78_zmax() },
        { 79, 6, M79_xmin(), M79_xmax(), M79_ymin(), M79_ymax(), M79_zmin(), M79_zmax() },
        { 80, 6, M80_xmin(), M80_xmax(), M80_ymin(), M80_ymax(), M80_zmin(), M80_zmax() },
        { 81, 6, M81_xmin(), M81_xmax(), M81_ymin(), M81_ymax(), M81_zmin(), M81_zmax() },
        // ---- C modules (sectorType = 9): M82-M85 ----
        { 82, 9, M82_xmin(), M82_xmax(), M82_ymin(), M82_ymax(), M82_zmin(), M82_zmax() },
        { 83, 9, M83_xmin(), M83_xmax(), M83_ymin(), M83_ymax(), M83_zmin(), M83_zmax() },
        { 84, 9, M84_xmin(), M84_xmax(), M84_ymin(), M84_ymax(), M84_zmin(), M84_zmax() },
        { 85, 9, M85_xmin(), M85_xmax(), M85_ymin(), M85_ymax(), M85_zmin(), M85_zmax() },
    };
}

// ---------------------------------------------------------------------------
// Lookup functions — all take raw Mu2e-frame coordinates, no transform needed
// ---------------------------------------------------------------------------

/// Returns the SectorBox name (e.g. "R3"), or empty optional if unmatched.
inline std::optional<std::string> findSectorName(
    const std::vector<SectorBox>& table,
    int sectorType, float x, float y, float z)
{
    for (const auto& box : table)
        if (box.sectorType == sectorType && box.contains(x, y, z))
            return box.name;
    return std::nullopt;
}

/// Returns the 0-based sector index (0=R1 ... 24=C4), or -1 if unmatched.
inline int findSectorIndex(
    const std::vector<SectorBox>& table,
    int sectorType, float x, float y, float z)
{
    for (int i = 0; i < (int)table.size(); ++i)
        if (table[i].sectorType == sectorType && table[i].contains(x, y, z))
            return i;
    return -1;
}

/// Returns the module index (0-85), or -1 if unmatched.
inline int findModuleIndex(
    const std::vector<ModuleBox>& table,
    int sectorType, float x, float y, float z)
{
    for (const auto& box : table)
        if (box.sectorType == sectorType && box.contains(x, y, z))
            return box.index;
    return -1;
}

// ---------------------------------------------------------------------------
// Diagnostic: verify coordinate frame and tolerance for sector matching.
// Call once at the start of main() with a known coincidence position.
// ---------------------------------------------------------------------------
inline void diagnoseSectorMatching(
    const std::vector<SectorBox>& sectorTable,
    const std::vector<ModuleBox>& moduleTable,
    float x_mc, float y_mc, float z_mc,
    int sectorType)
{
    std::cout << "\n=== SECTOR MATCHING DIAGNOSTIC ===\n";
    std::cout << "Input MC position (Mu2e frame): x=" << x_mc
              << " y=" << y_mc << " z=" << z_mc << "\n";
    std::cout << "sectorType = " << sectorType << "\n\n";

    std::cout << "--- All sector boxes with sectorType=" << sectorType << " ---\n";
    for (int i = 0; i < (int)sectorTable.size(); ++i) {
        const auto& box = sectorTable[i];
        if (box.sectorType == sectorType)
            std::cout << "  [" << i << "] " << box.name
                      << "  x:[" << box.xmin << "," << box.xmax << "]"
                      << "  y:[" << box.ymin << "," << box.ymax << "]"
                      << "  z:[" << box.zmin << "," << box.zmax << "]\n";
    }

    std::cout << "\n--- Tolerance sensitivity (sectorType=" << sectorType << ") ---\n";
    for (float tol : {0.0f, 50.0f, 100.0f, 200.0f, 500.0f}) {
        int nMatch = 0;
        std::string matchNames;
        for (const auto& box : sectorTable) {
            if (box.sectorType == sectorType && box.contains(x_mc, y_mc, z_mc, tol)) {
                ++nMatch;
                matchNames += box.name + " ";
            }
        }
        std::cout << "  tol=" << tol << "  matches=" << nMatch
                  << "  (" << matchNames << ")\n";
    }

    std::cout << "\n--- All module boxes with sectorType=" << sectorType << " ---\n";
    for (const auto& box : moduleTable) {
        if (box.sectorType == sectorType)
            std::cout << "  M" << box.index
                      << "  x:[" << box.xmin << "," << box.xmax << "]"
                      << "  y:[" << box.ymin << "," << box.ymax << "]"
                      << "  z:[" << box.zmin << "," << box.zmax << "]\n";
    }
    std::cout << "=== END DIAGNOSTIC ===\n\n";
}

// ---------------------------------------------------------------------------
// Sector names in 0-based index order (0=R1 ... 24=C4)
// ---------------------------------------------------------------------------
inline const std::vector<std::string>& getSectorNames() {
    static const std::vector<std::string> names = {
        "R1","R2","R3","R4","R5","R6",   // 0-5
        "L1","L2","L3",                   // 6-8
        "T1","T2","T3","T4","T5",        // 9-13
        "E1","E2",                        // 14-15
        "U1",                             // 16
        "D1","D2","D3","D4",             // 17-20
        "C1","C2","C3","C4"              // 21-24
    };
    return names;
}

// ---------------------------------------------------------------------------
// Histogram map initialiser — call once in main() before the event loop
// ---------------------------------------------------------------------------
inline void buildHistogramMaps(
    std::unordered_map<std::string, TH1F*>& h_total,
    std::unordered_map<std::string, TH1F*>& h_veto,
    std::unordered_map<std::string, TH1F*>& h_unveto)
{
    // Sector-level (R1…C4)
    for (const auto& name : getSectorNames()) {
        h_total [name] = new TH1F(("total_"  + name).c_str(), ("total_"  + name).c_str(), 100, 0, 100);
        h_veto  [name] = new TH1F(("veto_"   + name).c_str(), ("veto_"   + name).c_str(), 100, 0, 100);
        h_unveto[name] = new TH1F(("unveto_" + name).c_str(), ("unveto_" + name).c_str(), 100, 0, 100);
    }
    // Module-level (M0…M85)
    for (int m = 0; m <= 85; ++m) {
        std::string mname = "M" + std::to_string(m);
        h_total [mname] = new TH1F(("total_"  + mname).c_str(), ("total_"  + mname).c_str(), 100, 0, 100);
        h_veto  [mname] = new TH1F(("veto_"   + mname).c_str(), ("veto_"   + mname).c_str(), 100, 0, 100);
        h_unveto[mname] = new TH1F(("unveto_" + mname).c_str(), ("unveto_" + mname).c_str(), 100, 0, 100);
    }
    // Parent-letter totals (R, L, T, E, U, D, C)
    for (const std::string& letter : {"R","L","T","E","U","D","C"}) {
        h_total [letter] = new TH1F(("total_"  + letter).c_str(), ("total_"  + letter).c_str(), 100, 0, 100);
        h_veto  [letter] = new TH1F(("veto_"   + letter).c_str(), ("veto_"   + letter).c_str(), 100, 0, 100);
        h_unveto[letter] = new TH1F(("unveto_" + letter).c_str(), ("unveto_" + letter).c_str(), 100, 0, 100);
    }
}

// ---------------------------------------------------------------------------
// TEfficiency map builder — call after the event loop
// ---------------------------------------------------------------------------
inline void buildEfficiencyMaps(
    const std::unordered_map<std::string, TH1F*>& h_total,
    const std::unordered_map<std::string, TH1F*>& h_veto,
    const std::unordered_map<std::string, TH1F*>& h_unveto,
    std::unordered_map<std::string, TEfficiency*>& pEff_veto,
    std::unordered_map<std::string, TEfficiency*>& pEff_unveto)
{
    for (const auto& name : getSectorNames()) {
        if (h_total.at(name)->GetEntries() > 0) {
            pEff_veto  [name] = new TEfficiency(*h_veto.at(name),   *h_total.at(name));
            pEff_veto  [name]->SetName(("pEff_veto_"   + name).c_str());
            pEff_unveto[name] = new TEfficiency(*h_unveto.at(name), *h_total.at(name));
            pEff_unveto[name]->SetName(("pEff_unveto_" + name).c_str());
        }
    }
    for (const std::string& letter : {"R","L","T","E","U","D","C"}) {
        if (h_total.at(letter)->GetEntries() > 0) {
            pEff_veto  [letter] = new TEfficiency(*h_veto.at(letter),   *h_total.at(letter));
            pEff_veto  [letter]->SetName(("pEff_veto_"   + letter).c_str());
            pEff_unveto[letter] = new TEfficiency(*h_unveto.at(letter), *h_total.at(letter));
            pEff_unveto[letter]->SetName(("pEff_unveto_" + letter).c_str());
        }
    }
    for (int m = 0; m <= 85; ++m) {
        std::string mname = "M" + std::to_string(m);
        if (h_total.at(mname)->GetEntries() > 0) {
            pEff_veto  [mname] = new TEfficiency(*h_veto.at(mname),   *h_total.at(mname));
            pEff_veto  [mname]->SetName(("pEff_veto_"   + mname).c_str());
            pEff_unveto[mname] = new TEfficiency(*h_unveto.at(mname), *h_total.at(mname));
            pEff_unveto[mname]->SetName(("pEff_unveto_" + mname).c_str());
        }
    }
}

// ---------------------------------------------------------------------------
// Summary text-file writer — call after building TEfficiency maps.
// Writes veto efficiency (and errors) at 8, 40, 50, 100 PE for:
//   overall total, each letter (R/L/T/E/U/D/C), and each named sector (R1…C4).
// NOTE: requires #include <fstream> and #include <iomanip> (both included above).
// ---------------------------------------------------------------------------
inline void writeSummaryFile(
    const std::string& filename,
    TH1F* h_total_all,
    TH1F* h_veto_all,
    const std::unordered_map<std::string, TH1F*>& h_total,
    const std::unordered_map<std::string, TH1F*>& h_veto,
    const std::unordered_map<std::string, TEfficiency*>& pEff_veto)
{
    std::ofstream summary;
    summary.open(filename.c_str());
    if (!summary.is_open()) {
        std::cout << "ERROR: could not open summary file " << filename << "\n";
        return;
    }

    // bin index in TEfficiency is 1-based; threshold = 8 + (bin-1)*1
    const std::vector<int> bins    = {1, 33, 43, 93};  // 8, 40, 50, 100 PE
    const std::vector<int> pe_vals = {8, 40, 50, 100};

    auto writeBlock = [&](const std::string& label,
                          TEfficiency*        eff,
                          TH1F*               htot,
                          TH1F*               hpassed)
    {
        summary << "\n------------------------------------------\n";
        summary << "Label: " << label << "\n";
        summary << std::left
                << std::setw(8)  << "PE"
                << std::setw(12) << "Total"
                << std::setw(12) << "Passed"
                << std::setw(14) << "Efficiency"
                << std::setw(14) << "ErrorUp"
                << std::setw(14) << "ErrorLow"
                << "\n";
        for (int i = 0; i < (int)bins.size(); ++i) {
            int    bin    = bins[i];
            int    pe     = pe_vals[i];
            double total  = htot->GetBinContent(bin);
            double passed = hpassed->GetBinContent(bin);
            double effval = eff->GetEfficiency(bin);
            double errup  = eff->GetEfficiencyErrorUp(bin);
            double errlow = eff->GetEfficiencyErrorLow(bin);
            summary << std::left
                    << std::setw(8)  << pe
                    << std::setw(12) << total
                    << std::setw(12) << passed
                    << std::setw(14) << effval
                    << std::setw(14) << errup
                    << std::setw(14) << errlow
                    << "\n";
        }
    };

    // Overall
    if (h_total_all->GetEntries() > 0) {
        TEfficiency* pEff_total = new TEfficiency(*h_veto_all, *h_total_all);
        pEff_total->SetName("pEff_veto_all");
        writeBlock("ALL (total)", pEff_total, h_total_all, h_veto_all);
    }

    // Per letter
    for (const std::string& letter : {"R","L","T","E","U","D","C"}) {
        if (pEff_veto.count(letter))
            writeBlock(letter, pEff_veto.at(letter),
                       h_total.at(letter), h_veto.at(letter));
    }

    // Per named sector
    for (const auto& name : getSectorNames()) {
        if (pEff_veto.count(name))
            writeBlock(name, pEff_veto.at(name),
                       h_total.at(name), h_veto.at(name));
    }

    summary.close();
    std::cout << "Summary written to " << filename << "\n";
}

// ---------------------------------------------------------------------------
// Option enums and parsers
// ---------------------------------------------------------------------------
enum class CrvTimeAlgo  { Standard, Sector };
enum class CrvCuts      { None, TimeOnly, All };
enum class CrvSortAlgo  { YMax, Trigger, SectorNumber };

inline CrvTimeAlgo parseCrvTimeAlgo(const std::string& s) {
    if (s == "standard") return CrvTimeAlgo::Standard;
    if (s == "sector")   return CrvTimeAlgo::Sector;
    throw std::invalid_argument("Unknown CrvTimeAlgo: '" + s + "'. Valid: standard, sector");
}
inline CrvCuts parseCrvCuts(const std::string& s) {
    if (s == "none")     return CrvCuts::None;
    if (s == "timeOnly") return CrvCuts::TimeOnly;
    if (s == "all")      return CrvCuts::All;
    throw std::invalid_argument("Unknown CrvCuts: '" + s + "'. Valid: none, timeOnly, all");
}
inline CrvSortAlgo parseCrvSortAlgo(const std::string& s) {
    if (s == "ymax")         return CrvSortAlgo::YMax;
    if (s == "trigger")      return CrvSortAlgo::Trigger;
    if (s == "sectorNumber") return CrvSortAlgo::SectorNumber;
    throw std::invalid_argument("Unknown CrvSortAlgo: '" + s + "'. Valid: ymax, trigger, sectorNumber");
}

// ---------------------------------------------------------------------------
// Everything below is unchanged from the original Defines.hh
// ---------------------------------------------------------------------------

template <typename T>
inline void debugPrintVectorVec(const std::vector<T>& vec, const std::string& name) {
    std::cout << "DEBUG: vector '" << name << "' size = " << vec.size() << std::endl;
}

inline void debugPrintVectorFloat(const ROOT::VecOps::RVec<Float_t>& vec, const std::string& name) {
    std::cout << "DEBUG: vector '" << name << "' size = " << vec.size() << std::endl;
}

inline void debugPrintVectorInt(const ROOT::VecOps::RVec<Int_t>& vec, const std::string& name) {
    std::cout << "DEBUG: vector '" << name << "' size = " << vec.size() << std::endl;
}

std::vector<mu2e::TrackEvent> makeTrackEvent(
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
    const ROOT::VecOps::RVec<Float_t>& trkpid
					     );


std::vector<mu2e::TrackEvent> makeTruthTrackEvent(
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
    const ROOT::VecOps::RVec<Bool_t>& trk_opainter
                                             );



std::vector<mu2e::TrackEvent> makeTrackEvent_Plane(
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
    const ROOT::VecOps::RVec<Float_t>& track_goodfit,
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
    const ROOT::VecOps::RVec<Float_t>& plane_primary_x,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_y,
    const ROOT::VecOps::RVec<Float_t>& plane_primary_z,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_x,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_y,
    const ROOT::VecOps::RVec<Float_t>& plane_pos_z);

std::vector<mu2e::TrackEvent> printSimInfo(
    const std::vector<std::vector<mu2e::SimInfo>>& simInfo,
    int eventnum,
    int event_subrun);

mu2e::CrvHitInfoReco find_trigger_crvcoinc(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
float set_crv_min_dT(mu2e::TrackEvent& trackEvent0, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
float set_crv_absolute_min_dT(mu2e::TrackEvent& trackEvent0, const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco min_dT_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco trigger_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time);
mu2e::CrvHitInfoReco ymax_coincidence_sort(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs);
float findCRVPEThresholdCompare(const mu2e::CrvHitInfoReco& crvcoinc);
std::map<std::array<float, 4>, std::array<float, 4>> find_PEsPerLayer(mu2e::CrvHitInfoReco crvcoinc);

inline mu2e::SimInfo findPrimaryParent(const std::vector<mu2e::SimInfo>& genealogy)
{
    if (genealogy.empty()) return mu2e::SimInfo();
    auto it = std::max_element(genealogy.begin(), genealogy.end(),
        [](const mu2e::SimInfo& a, const mu2e::SimInfo& b) {
            return a.mom.R() < b.mom.R();
        });
    return *it;
}

inline mu2e::SimInfo findTrackParent(const std::vector<mu2e::SimInfo>& genealogy, bool debug = false)
{
    if (genealogy.empty()) return mu2e::SimInfo();
    auto it = std::max_element(genealogy.begin(), genealogy.end(),
        [debug](const mu2e::SimInfo& a, const mu2e::SimInfo& b) {
            if (debug) std::cout << "comparing nhits: " << a.nhits << " vs " << b.nhits << std::endl;
            return a.nhits < b.nhits;
        });
    if (debug && it != genealogy.end())
        std::cout << "max nhits = " << it->nhits << ", pdg = " << it->pdg << std::endl;
    return *it;
}

inline std::vector<mu2e::TrackEvent> tracks_pass_downstream(const std::vector<mu2e::TrackEvent>& trackEvents)
{

  std::vector<mu2e::TrackEvent> filtered;
  filtered.reserve(trackEvents.size());

  for (const auto& trackEvent : trackEvents) {
    // downstream is encoded as 0
    if (trackEvent.get_upstream() == 0)
      filtered.push_back(trackEvent);
  }

  
    return filtered;
}

inline std::vector<mu2e::TrackEvent> tracks_pass_entrance(
    const std::vector<mu2e::TrackEvent>& trackEvents)
{
  std::vector<mu2e::TrackEvent> filtered;
  filtered.reserve(trackEvents.size());

  //  bool any = false;
  for (const auto& trackEvent : trackEvents)
    {
      if (trackEvent.get_pass_entrance() > 0)
	//    any = true;
	filtered.push_back(trackEvent);
    }
  //if (any == true)
  //  return trackEvents;
  //else
  return filtered;
}

inline std::vector<mu2e::TrackEvent> tracks_pass_goodfit_and_status(
    const std::vector<mu2e::TrackEvent>& trackEvents)
{
  std::vector<mu2e::TrackEvent> filtered;
  filtered.reserve(trackEvents.size());

  //bool any = false;
  for (const auto& trackEvent : trackEvents)
      {
	// Use fit confidence as proxy for good-fit gate
        if (trackEvent.get_trk_fitcon() > 1e-5 && trackEvent.get_trk_status() >= 0)
	  filtered.push_back(trackEvent);
      }
  //  if (any == true)
  //  return trackEvents;
  //else
  //  return {};
  return filtered;
}

inline std::vector<mu2e::TrackEvent> tracks_pass_upstream_veto(
    const std::vector<mu2e::TrackEvent>& trackEvents)
{
  std::vector<mu2e::TrackEvent> filtered;                                      
  filtered.reserve(trackEvents.size());                                                                                                                
  //bool any = false;
  for (const auto& trackEvent : trackEvents)
      {
        if (trackEvent.get_upstream_veto() > 0)
	  //      any = true;
          filtered.push_back(trackEvent);                                                                                                              
      }
  //  if (any == true)
  //return trackEvents;
  //else
  //return {};
  return filtered;                                                                                                                                 
}

inline std::vector<mu2e::TrackEvent> tracks_is_electron(
    const std::vector<mu2e::TrackEvent>& trackEvents)
{
  std::vector<mu2e::TrackEvent> filtered;
  filtered.reserve(trackEvents.size());

  for (const auto& trackEvent : trackEvents) {
    if (trackEvent.get_track_pdg() == 11)// || trackEvent.get_track_pdg() == -11)
      filtered.push_back(trackEvent);
  }

  return filtered;
}



inline std::vector<mu2e::TrackEvent> tracks_pass_trkpid(
    const std::vector<mu2e::TrackEvent>& trackEvents,
    int requested_trkpid,
    float trkpid_cut)
{

    std::vector<mu2e::TrackEvent> filtered;
    filtered.reserve(trackEvents.size());


    for (const auto& trackEvent : trackEvents) {
      // optional PDG guard + score cut
      const bool pdg_ok =
          (requested_trkpid == 11) ? (trackEvent.get_track_pdg() == 11) :
          (requested_trkpid == 13) ? (std::abs(trackEvent.get_track_pdg()) == 13) : true;
      if (pdg_ok && trackEvent.get_trkpid_score() > trkpid_cut)
        filtered.push_back(trackEvent);
    }
    
    return filtered;
}


inline std::vector<mu2e::TrackEvent> tracks_pass_multitrack(const std::vector<mu2e::TrackEvent>& trackEvents)
{
  std::vector<mu2e::TrackEvent> filtered;
  filtered.reserve(trackEvents.size());

  for (const auto& trackEvent : trackEvents)
      {
        if (trackEvent.get_no_multi_trk_veto() == 1)
	  filtered.push_back(trackEvent);
      }

  return filtered;
}
							    


inline bool coinc_pass_crv_quality_cut(const mu2e::CrvHitInfoReco& crvcoinc)
{

  return (crvcoinc.PEs > 180.0f &&
            crvcoinc.PEs / crvcoinc.nHits > 18.0f &&
            crvcoinc.timeEnd - crvcoinc.timeStart < 69.0f &&
            crvcoinc.timeEnd > crvcoinc.timeStart &&
            crvcoinc.nHits >= 5);
  /*
  return (crvcoinc.PEs > 336.0f &&
            crvcoinc.PEs / crvcoinc.nHits > 21.0f &&
            crvcoinc.timeEnd - crvcoinc.timeStart < 66.0f &&
            crvcoinc.timeEnd > crvcoinc.timeStart &&
            crvcoinc.nHits >= 6);
  */
}

inline bool coinc_pass_crv_quality_cut2(const mu2e::CrvHitInfoReco& crvcoinc)
{
    return (crvcoinc.PEs / crvcoinc.nHits > 16.0f &&
            crvcoinc.timeEnd - crvcoinc.timeStart < 66.0f &&
            crvcoinc.timeEnd > crvcoinc.timeStart &&
            crvcoinc.nHits >= 6);
}

inline bool coinc_pass_crv_quality_cut_aw(const mu2e::CrvHitInfoReco& crvcoinc)
{
    return (crvcoinc.PEs / crvcoinc.nHits > 25.0f &&
            crvcoinc.timeEnd - crvcoinc.timeStart < 175.0f &&
            crvcoinc.timeEnd > crvcoinc.timeStart &&
            crvcoinc.nHits >= 15);
}

inline bool coinc_pass_crv_start_end_time_cut(const mu2e::CrvHitInfoReco& crvcoinc, float cutoff)
{
    return (crvcoinc.timeStart < cutoff);
}

inline bool all_coinc_pass_crv_start_end_time_cut(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,float cutoff)
{
    for (const auto& crvcoinc : crvcoincs)
      if (!coinc_pass_crv_start_end_time_cut(crvcoinc,cutoff)) return false;
    return true;
}

inline bool track_pass_all_crv_cut(const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float cutoff)
{
    for (const auto& crvcoinc : crvcoincs)
        if (!coinc_pass_crv_quality_cut(crvcoinc) ||
            !coinc_pass_crv_start_end_time_cut(crvcoinc,cutoff)) return false;
    return true;
}

inline bool coinc_pass_sector_crv_time_cut(mu2e::CrvHitInfoReco& crvcoinc, float trkfit_time)
{
    constexpr float buffer = 5.0f;
    bool passCRV = true;
    float min_dT = trkfit_time - crvcoinc.time;
    float z = crvcoinc.pos.Z();
    int sectorType = crvcoinc.sectorType;
    bool neg_angle = crvcoinc.angle < 0;

    int region;
    if (sectorType == 3)
        region = (z < -5727.1f) ? 0 : (z < 1500.0f) ? 1 : 2;
    else if (sectorType == 1 || sectorType == 2)
        region = (z < -6300.0f) ? 0 : (z < 1500.0f) ? 1 : 2;
    else if (sectorType == 4 || sectorType == 5)
        region = (z < -5727.1f) ? 0 : 1;
    else
        region = 2;

    float min_cut = -9999.0f, max_cut = -9999.0f;

    if (sectorType == 3) {
        if (region == 0) {
            if (neg_angle) { min_cut = (z > -8211.1f) ? -2.0f : 12.0f; max_cut = (z > -8211.1f) ? 100.0f : 102.0f; }
            else           { min_cut = 0.0f; max_cut = 94.0f; }
        } else if (region == 1) { min_cut = neg_angle ? -10.0f : 8.0f;  max_cut = neg_angle ? 134.0f : 118.0f; }
        else                    { min_cut = 16.0f;                        max_cut = neg_angle ? 162.0f : 148.0f; }
    } else if (sectorType == 1) {
        if (region == 0)      { min_cut = neg_angle ? 8.0f : 24.0f;  max_cut = neg_angle ? 92.0f  : 74.0f;  }
        else if (region == 1) { min_cut = neg_angle ? 14.0f : 6.0f;  max_cut = neg_angle ? 124.0f : 146.0f; }
        else                  { min_cut = neg_angle ? 44.0f : 80.0f; max_cut = 146.0f; }
    } else if (sectorType == 2) {
        if (region == 0)      { min_cut = neg_angle ? 28.0f : 8.0f;  max_cut = neg_angle ? 70.0f  : 58.0f;  }
        else if (region == 1) { min_cut = neg_angle ? 8.0f  : 10.0f; max_cut = neg_angle ? 92.0f  : 114.0f; }
        else                  { min_cut = neg_angle ? 34.0f : 96.0f; max_cut = neg_angle ? 124.0f : 124.0f; }
    } else if (sectorType == 4 || sectorType == 5) {
        if (region == 0) { min_cut = neg_angle ? -2.0f : -4.0f; max_cut = neg_angle ? 106.0f : 116.0f; }
        else             { min_cut = 0.0f; max_cut = 0.0f; }
    } else if (sectorType == 6 || sectorType == 9) {
        if (region == 2) { min_cut = neg_angle ? 56.0f : 72.0f; max_cut = neg_angle ? 126.0f : 162.0f; }
        else             { min_cut = 0.0f; max_cut = 0.0f; }
    }

    if (min_cut > -9000.0f && min_dT > min_cut - buffer && min_dT < max_cut + buffer)
        passCRV = false;

    return passCRV;
}

inline bool pass_sector_crv_time_cut(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    const std::vector<mu2e::CrvHitInfoMC>& crvcoincsmc,
    float trkfit_time)
{
    constexpr float buffer = 5.0f;
    bool passCRV = true;

    for (int coinc_index = 0; coinc_index < (int)crvcoincs.size(); coinc_index++) {
        mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(coinc_index);
        mu2e::CrvHitInfoMC crvcoincmc = crvcoincsmc.at(coinc_index);
        float min_dT = trkfit_time - crvcoinc.time;
        float z = crvcoincmc.pos.Z();
        int sectorType = crvcoinc.sectorType;
        bool neg_angle = crvcoinc.angle < 0;

        int region;
        if (sectorType == 3)
            region = (z < -5727.1f) ? 0 : (z < 1500.0f) ? 1 : 2;
        else if (sectorType == 1 || sectorType == 2)
            region = (z < -6300.0f) ? 0 : (z < 1500.0f) ? 1 : 2;
        else if (sectorType == 4 || sectorType == 5)
            region = (z < -5727.1f) ? 0 : 1;
        else
            region = 2;

        float min_cut = -9999.0f, max_cut = -9999.0f;

        if (sectorType == 3) {
            if (region == 0) {
                if (neg_angle) { min_cut = (z > -8211.1f) ? -2.0f : 12.0f; max_cut = (z > -8211.1f) ? 100.0f : 102.0f; }
                else           { min_cut = 0.0f; max_cut = 94.0f; }
            } else if (region == 1) { min_cut = neg_angle ? -10.0f : 8.0f;  max_cut = neg_angle ? 134.0f : 118.0f; }
            else                    { min_cut = 16.0f;                        max_cut = neg_angle ? 162.0f : 148.0f; }
        } else if (sectorType == 1) {
            if (region == 0)      { min_cut = neg_angle ? 8.0f : 24.0f;  max_cut = neg_angle ? 92.0f  : 74.0f;  }
            else if (region == 1) { min_cut = neg_angle ? 14.0f : 6.0f;  max_cut = neg_angle ? 124.0f : 146.0f; }
            else                  { min_cut = neg_angle ? 44.0f : 80.0f; max_cut = 146.0f; }
        } else if (sectorType == 2) {
            if (region == 0)      { min_cut = neg_angle ? 28.0f : 8.0f;  max_cut = neg_angle ? 70.0f  : 58.0f;  }
            else if (region == 1) { min_cut = neg_angle ? 8.0f  : 10.0f; max_cut = neg_angle ? 92.0f  : 114.0f; }
            else                  { min_cut = neg_angle ? 14.0f : 96.0f; max_cut = neg_angle ? 124.0f : 124.0f; }
        } else if (sectorType == 4 || sectorType == 5) {
            if (region == 0) { min_cut = neg_angle ? -2.0f : -4.0f; max_cut = neg_angle ? 106.0f : 116.0f; }
        } else if (sectorType == 6 || sectorType == 9) {
            if (region == 2) { min_cut = neg_angle ? 56.0f : 72.0f; max_cut = neg_angle ? 126.0f : 162.0f; }
        }

        if (min_cut > -9000.0f && min_dT > min_cut - buffer && min_dT < max_cut + buffer)
            passCRV = false;
    }

    return passCRV;
}

inline bool pass_sector_crv_time_cut_standard(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs,
    float trkfit_time)
{
    constexpr float min_dT_cut = 0.0f;
    constexpr float max_dT_cut = 150.0f;
    for (const auto& crvcoinc : crvcoincs) {
        const float dT = trkfit_time - crvcoinc.time;
        if (dT > min_dT_cut && dT < max_dT_cut) return false;
    }
    return true;
}

inline bool coinc_pass_sector_crv_time_cut_standard(mu2e::CrvHitInfoReco& crvcoinc, float trkfit_time)
{
    constexpr float min_dT_cut = 0.0f;
    constexpr float max_dT_cut = 150.0f;
    const float dT = trkfit_time - crvcoinc.time;
    return !(dT > min_dT_cut && dT < max_dT_cut);
}

void printPEsPerLayer(const mu2e::CrvHitInfoReco& crvcoinc);

inline std::vector<mu2e::CrvHitInfoReco> vetoed_coincidences_standard(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)
{
    std::vector<mu2e::CrvHitInfoReco> vetoed;
    for (int i = 0; i < (int)crvcoincs.size(); ++i) {
        mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(i);
        if (!coinc_pass_sector_crv_time_cut_standard(crvcoinc, trkfit_time))
            vetoed.push_back(crvcoinc);
    }
    return vetoed;
}

inline std::vector<mu2e::CrvHitInfoReco> vetoed_coincidences_sector(
    const std::vector<mu2e::CrvHitInfoReco>& crvcoincs, float trkfit_time)
{
    std::vector<mu2e::CrvHitInfoReco> vetoed;
    for (int i = 0; i < (int)crvcoincs.size(); ++i) {
        mu2e::CrvHitInfoReco crvcoinc = crvcoincs.at(i);
        if (!coinc_pass_sector_crv_time_cut(crvcoinc, trkfit_time))
            vetoed.push_back(crvcoinc);
    }
    return vetoed;
}

#endif // DEFINES_HH
