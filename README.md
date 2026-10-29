# singleElectron

This repository contains tools to process mu2e event ntuples using ROOT RDataFrame. The top-level build helper is `compile_mu2e.sh`. The main analysis program included here is `truthPDGEventWide_all`, which creates an `EventWide` object to define RDataFrame transformations, create per-event `TrackEvent` objects, apply cuts, and write out trees/histograms. 

This README explains how to set up the environment, build, and run the main program, and describes how `EventWide` and the cuts system work.

---

## Prerequisites

- mu2e environment tools available (commands `mu2einit` and `muse setup HEAD`).
- CMake and a C++ compiler supporting C++20.
- Dependencies managed via Spack (optional). The compile script tries to detect Spack package prefixes; if you do not use Spack, ensure required libraries (ROOT, CLHEP, VDT, nlohmann-json, etc.) are available in your environment.
- Standard build tools (make, ninja, etc.), depending on your preferred CMake generator.

---

## Quick setup & compile

1. Clone the repository and enter it:
   ```
   git clone https://github.com/natalieharrison2718/singleElectron.git
   cd singleElectron
   ```

2. Prepare the Mu2e environment (from repo top-level):
   ```
   mu2einit
   muse setup HEAD
   ```

3. Make the compile script executable (if not already) and run it:
   ```
   chmod +x compile_mu2e.sh
   ./compile_mu2e.sh
   ```
   - The script creates an out-of-source build directory `run_dir`.
   - All build artifacts and resulting binaries are placed in `run_dir`.

4. Subsequent rebuilds (after editing source):
   ```
   cd run_dir
   make -j 8                 # or: cmake --build . -- -j 8
   ```

---

If you are not using Spack, ensure required dependencies (ROOT, CLHEP, VDT, nlohmann-json, etc.) are available in your environment or set `CMAKE_PREFIX_PATH` manually before running the script.

---

# Documentation for running analysis not completed yet

```
./truthPDGEventWide_all_2025 ../trkana_files/MDC2025au_best_v1_1/CeMLeadingLogMix1BB_MDC2025au_best_v1_1.txt CeMLeadingLogMix1BB_MDC2025au_best_v1_1_test.txt selections_cutflow_style_cut75_old none
```

will produce a cutflow file in run_dir and a TTree in a root file if you've made a directory called output_dir.

The cutflow is in a file in run_dir called:
```
rdf_report_truth_PDG_selections_cutflow_style_cut75_oldCeMLeadingLogMix1BB_MDC2025au_best_v1_1_test.txt
```

The output tree contains the input tree with all filters applied up to the CRV veto (so no veto applied). You have to apply that yourself with the min_dT information and t0 from the track entrance.


# Cuts
SU2020b was the standard cutset we used for Run 2, but the new format of cuts is shown in selections_cutflow_style_cut75_old.json, so you will need to adopt the cuts to that format. 