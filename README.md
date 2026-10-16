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

## Version5 CRV efficiency diagnostics

`src/efficiencyMTMulti_Version5.cc` buffers candidate S1 responses and S234
quality/residual information per ROOT slot. After `ForeachSlot()` finishes, it
builds the PE-threshold summaries, residual-band cross-tabs, cumulative distance
scans, and failure dumps. Selection rules, output names/schemas, and observational
S1 categories are unchanged; debug row order is not guaranteed under implicit MT.

Buffer memory grows with candidate count. With `WRITE_DEBUG_FAILS = true`, nominal
failures also retain the reference-hit values needed for the existing debug trees
and text dumps. Set it to `false` for timing runs without detailed failure output;
aggregate diagnostics remain enabled. Event-loop and diagnostic-aggregation times
are reported separately, so compare total runtime as well as event-loop rate.
Version5 is not currently an active target in `src/CMakeLists.txt`.

The S234 track-quality acceptance diagnostic reports, for each residual cut in
`S234_DISTANCE_SCAN_MM` and for the nominal cut, the fraction of valid,
unambiguous S2/S3/S4 triplets whose S3 residual from the S2/S4 line passes the
cut (no S1 requirement), with binomial and 68.27% Clopper-Pearson uncertainties.
It is written to `S234_trackQualityEfficiency.{csv,root,pdf}` in the efficiency
plot directory. It is a geometric, observational quantity, not particle
identification.

The existing CSV `efficiency`, `passed`, `failed`, and interval columns retain
their **geometric acceptance** meaning. Appended `veto_total_retained`,
`veto_passed`, and `veto_failed` count the candidates retained by each residual
cut and their S1 combined-OR response at `MIN_PE_THRESHOLD` (8 PE).
`veto_efficiency = veto_passed / veto_total_retained` and
`veto_inefficiency = veto_failed / veto_total_retained`. The denominator has
**no S1 requirement**, so absent or out-of-time S1 remains a failure.
Both fractions have explicit CP68 bounds; inefficiency bounds are
`[1 - efficiency_upper, 1 - efficiency_lower]`, and their binomial error is
shared. Empty denominators give NaN. The `trackQualityCounts` ROOT tree has
matching appended fields. These residual-scan outputs remain independent of
the configured CLI quality cuts; the separately labeled `trkQual` families use
those configured cuts.

An independent three-point line-fit scan uses
`Q = sum(d_perpendicular^2)` for the unweighted best-fit infinite 3D line
through the S2/S3/S4 centroid. Q is in mm², not a calibrated chi-square or
reduced chi-square: no positional uncertainties are assumed. It measures only
relative track quality, not particle identity or S1 acceptance.
`S234_LINE_FIT_Q_SCAN_MM2` defines inclusive cuts applied to the same valid,
unambiguous reference **before** the nominal residual cut, with no S1 requirement.
`S234_lineFitQuality.{csv,root,pdf,txt}` reports retained fractions and conditional
S1 efficiencies (combined OR and each side at `MIN_PE_THRESHOLD`), including a
no-cut baseline and absolute efficiency shifts in the CSV/ROOT tables. Empty
denominators give NaN and are omitted from graphs. Invalid Q values remain in the
reference denominator, fail finite Q cuts, and are counted separately. The
existing residual-based selection and diagnostics remain unchanged for comparison.

### Normalized S1 inefficiency vs PE threshold (log y)

For each enabled mode (`S23`, and the nominal selected `S234`), Version5 also
writes `<MODE>_inefficiencyVsPE.{csv,root,txt}` and three log-y PDFs to
`PLOT_DIR`. The existing efficiency and failed-count plots are kept unchanged;
`<MODE>_thresholdFailedEvents.pdf` shows **raw failed counts**, not a
normalized inefficiency.

Every series uses the same denominator as the existing efficiency: the mode's
candidates, with the same S1 time-compatibility rule (both candidate-window
endpoints within `MAX_TIME_DIFF_S1`) and no S1 requirement. At PE threshold T:

- `nominal_at_least_M_of_4` (M = `MIN_LAYERS`, currently 3): one side passes if
  at least M layers have PE >= T in **one** compatible S1 coincidence (layers
  are never pooled across coincidences); combined = side0 OR side1. This is the
  existing definition.
- `at_least_1_of_4`: one side passes if at least one layer has PE >= T in a
  compatible coincidence; combined = side0 OR side1. This is a multiplicity
  requirement, not a fixed-layer efficiency.
- `single_layer`: a fixed layer (`layer_index`, 0-based, 0..3) passes on one
  side if some compatible coincidence has `sidePEsPerLayer[2*layer+side] >= T`;
  combined = side0 OR side1 of that same layer. Layers are not averaged.

NaN PEs never pass; candidates with no compatible S1 coincidence fail every
series. Inefficiency = failures/total = 1 - efficiency, with a central 68.27%
Clopper-Pearson interval computed on the failure count (efficiency interval =
`[1 - ineff_upper, 1 - ineff_lower]`). Zero failures are stored as 0 in the
CSV/ROOT outputs and drawn as an open down-triangle at the interval upper bound.
Zero denominators are stored as NaN and drawn as a "no candidates" note with no
points. The log-y range is chosen from the data and interval endpoints. Lower
error bars are only clipped graphically at the plot floor, never in the stored
numbers.

PDFs: `<MODE>_inefficiencyVsPE_atLeast3of4_logy.pdf` (nominal combined/side0/side1),
`<MODE>_inefficiencyVsPE_singleLayer_logy.pdf` (side 0, side 1, combined panels:
four layers plus the nominal reference), and
`<MODE>_inefficiencyVsPE_atLeast1of4_vs_atLeast3of4_logy.pdf` (direct overlay
per combined/side0/side1). The `3` in these names follows `MIN_LAYERS`. The CSV has columns `mode, selection_type,
required_layers, layer_index (NA if not a fixed layer), side, pe_threshold,
total, passes, failures, efficiency, inefficiency, inefficiency/efficiency CP68
endpoints, plotted_as`. The ROOT file has the same counts in tree `inefficiency`
(`layerIndex = -1` if not a fixed layer), plus unclipped graphs per series and
separate zero-failure upper-limit graphs. Post-loop checks confirm that
pass + fail = total, that at-least-1 >= nominal multiplicity and >= each single
layer, that combined is consistent with side0 OR side1, and that counts are
nested in threshold.

These are candidate-level observed responses, not intrinsic or
geometry-corrected per-layer efficiencies, and not particle identification.
Multiple candidates in one event and nested thresholds are correlated. The
intervals are pointwise diagnostics, not independent comparisons or tests of
significance.

Synthetic tests (no data needed) cover threshold equality, side indexing, no or
out-of-time S1, NaN PEs, layers from different coincidences (must not pass
3 of 4), per-side coincidences, aggregation, intervals, and output files:

```
g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
    tests/efficiencyMTMulti_Version5_inefficiency_test.cc \
    $(root-config --libs) -o /tmp/v5_ineff_test && /tmp/v5_ineff_test
```

The test includes the analysis source with `EFFICIENCY_V5_NO_MAIN` defined and
writes its outputs under a temporary directory.

The S234 timing-quality test checks cumulative weighted and legacy residual
selections, S1 timing partitions, timing-fit validity, and output reconciliation:

```
g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
    tests/efficiencyMTMulti_timingQuality_test.cc \
    $(root-config --libs) -lROOTDataFrame \
    -o /tmp/efficiency_timing_quality_test && /tmp/efficiency_timing_quality_test
```

`efficiencyMTMulti.cc` writes the post-loop diagnostic family
`S234_timingQualityByTrkQual.{root,csv,txt}` to the configured output directory.
It uses valid, unambiguous merged S234 candidates **before** nominal distance
or configured trkQual cuts, without changing any efficiency denominator.
Selections include a no-cut reference and inclusive cuts from
`S234_WEIGHTED_CHI2NDOF_SCAN` (weighted spatial chi-square/ndof) and
`S234_DISTANCE_SCAN_MM` (legacy S3 residual distance). These are distinct
families: weighted cuts require all three `--s2/--s3/--s4-long-axis` options;
otherwise their availability is false and their counts are `-1`, not legacy
substitutes. The no-cut reference and legacy family remain available.

Each selection is split by `response.timeCompatibleS1 > 0` versus `== 0`,
independent of PE. The latter includes missing S1, counted separately.
The four S234-only timing metrics are free-slope RMS, best fixed-speed RMS,
delta RMS, and signed effective inverse beta. ROOT histograms retain flows;
CSV, ROOT count trees, and notes report candidates, distinct `(run,subrun,event)`
counts, timing/metric validity, underflow/overflow, and explicit normalization
denominators. Normalization divides by finite valid metric entries **including
flows**, so the visible bins alone need not integrate to one; empty groups stay
empty. Multiple candidates per event and cumulative slices are correlated.

PDFs named `S234_timingQuality_<family>_...` include per-selection raw/normalized
S1-group comparisons, `_raw_multipanel` and `_unitArea_multipanel` overviews,
`_allSelections_raw` and `_allSelections_unitArea` overlays, and
`_medianVsCut` summaries for each metric.

The main `efficiencyMTMulti.cc` shutdown regression exercises batch S1 and
normalized-inefficiency plotting, debug-tree persistence, and explicit debug-file
destruction (including a missing-tree case), without an input dataset:

```
g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
    tests/efficiencyMTMulti_shutdown_test.cc \
    $(root-config --libs) -o /tmp/efficiency_shutdown_test && /tmp/efficiency_shutdown_test
```

It treats ROOT warnings/errors as failures and writes to a temporary directory.
Compile the main analysis with `-DEFFICIENCY_DEBUG_CLEANUP` to print markers
before mode finalization, before final S1 plotting, and after its canvases have
been destroyed. Normal builds do not print these markers.

### All-combinations comparison in `efficiencyMTMulti.cc`

This executable now runs the existing S23/S234 modes **and** parallel
all-combinations modes (controlled by the existing `DO_S23`/`DO_S234` constants).
It enumerates each accepted index pair/triplet once; shared hits do not remove
tuples, and no multiplicity cap is applied. Multiplicity histogram overflow is
retained, not discarded.

The denominators are independent of S1:

| Prefix | Denominator |
| --- | --- |
| `S23` | Connected merged S23 components, without ambiguity rejection |
| `S23_allCombinations` | All time-compatible S23 index pairs |
| `S234_mergedTimeOnly` | Connected merged S234 components **before** ambiguity/geometry cuts |
| `S234_allCombinations` | All time-compatible S234 index triplets, **without** geometry/fit/ambiguity cuts |
| `S234` | Existing unambiguous, valid merged S234 components, distance **<=100 mm** |
| `S234_allCombinations_nominal` | All triplets with valid infinite-S2/S4-line distance **<=100 mm** |

“Unique” means connected components, **not** at most one candidate per event.
The shared-index OR corresponding-sector close-time graph and its transitive
merging are unchanged. Nominal S234 comparisons apply the same geometry and
inclusive distance cut, but component ambiguity rejection has no tuple-level
equivalent: their differences must not be attributed solely to deduplication.
Raw/time-only comparisons isolate counting/merging without additional quality
cuts. A merged component's S1 time window spans all its member hits, whereas a
tuple's window spans that tuple only; response differences can therefore also
reflect those different windows.

The normalized S234 PE analysis also writes explicit policy families:

| Prefix | Counting and selection policy |
| --- | --- |
| `S234_noTrkQual` | Time-compatible merged components, including ambiguous components; no geometry, fit, or quality requirement |
| `S234_allCombinations_noTrkQual` | Every time-compatible tuple, independently counted; no geometry, fit, or quality requirement |
| `S234_trkQual` | Geometrically valid, unambiguous merged components passing the configured cuts |
| `S234_allCombinations_trkQual` | Geometrically valid tuples passing the same cuts independently per tuple; no component-ambiguity rejection |

For example, run `efficiencyMTMulti --distance-mm 300 --free-rms 1.5` to apply
both inclusive requirements (`distance <= 300 mm` AND `free-slope RMS <= 1.5`)
to the `trkQual` families. Specifying any quality cut uses exactly the enabled
cuts; it does not also impose the legacy 100 mm distance threshold. With no
quality cuts specified, `trkQual` explicitly defaults to valid geometry and
distance `<=100 mm` (timing and weighted-fit cuts off). A weighted chi2/ndof cut
requires all three explicit long-axis options and a valid converged weighted fit.
The noTrkQual families never acquire this default cut. The original `S234`,
`S234_allCombinations`, and nominal comparison outputs remain available with
their historical denominators.

Each family writes the same PE-threshold series for combined_OR, side0, and
side1, including fixed layers, `>=1` layer, and `>=MIN_LAYERS` in one
coincidence. Its plots show the active cuts, counting/ambiguity policy, 8 PE
pass/fail/denominator counts, candidate retention relative to that mode's own
noTrkQual baseline, and how many distinct input events contributed candidates
out of the total events processed. Candidate denominators need not agree across
merged-component and tuple counting. `S234_<policy>_uniqueVsAllCombinations`
comparison plots show the S1 response for merged S2/S3/S4 components versus
raw S2/S3/S4 tuples; S1 is a response, not an added denominator requirement.

All modes use the same modern response: S23 `|t2-t3|<=25`, S234
`max(t)-min(t)<=25`, and S1 within **50 of both window endpoints**. A nominal
pass requires >=3/4 layers on one side of **one** compatible S1 coincidence;
combined means side0 OR side1. Multiple compatible S1 coincidences cannot
double-count a tuple or pool layers for the multiplicity requirement. Fixed-layer
and >=1-layer series use the same existing definitions. NaN PE never passes
(positive infinite PE retains the existing comparison behavior). Nonfinite
candidate/S1 times are now explicitly rejected in both modern and tuple modes:
this fixes NaN S4 times being hidden by `min/max` and NaN S1 times slipping
through rejection comparisons. Raw tuples retain invalid **positions**.

This reproduces legacy **counting**, not the old macro's full selection.
That macro used a 30-unit spread, S1 in `[tFirst-30,tLast+30]`, and an
existence-only numerator with no PE requirement. No exact-macro or invented
PE-dependent version of that numerator is included here.

All files are under `../../plots/efficiency` relative to the working directory.
For each prefix above, outputs include:

- `<prefix>_thresholdEff.pdf`, `<prefix>_thresholdFailedEvents.pdf`;
- `uniqueTracksPerEvent_<prefix>.pdf` (the historical filename; new modes
  explicitly describe tuples/components in the plot);
- `<prefix>_inefficiencyVsPE_atLeast3of4_logy.pdf`,
  `<prefix>_inefficiencyVsPE_singleLayer_logy.pdf`,
  `<prefix>_inefficiencyVsPE_atLeast1of4_logy.pdf`;
- `<prefix>_inefficiencyVsPE.{root,csv,txt}`: ROOT tree **`inefficiency`**
  has aggregate response rows per mode/policy, response type, side, layer and PE,
  with integer total/passes/failures, efficiency/inefficiency and pointwise
  68.27% Clopper–Pearson bounds. Shared-hit tuples, candidates in one event and
  nested thresholds are correlated: these are **descriptive** intervals, not
  independent-trial significance claims.

`uniqueTracksPerEvent_<prefix>.{root,csv}` persist multiplicity bin counts,
including underflow/overflow (ROOT tree **`trackMultiplicity`**). Diagnostic
response plots also write `*_8PECounts.{root,csv}` with tree **`counts8PE`**;
their count-table pages distinguish each cut/bin and side. Track-quality
acceptance and Q-binned response ROOT files additionally contain integer-count
trees **`trackQualityCounts`** and **`vetoEfficiencyCounts`**, respectively.

Overlays are `S23_timeOnly_combinationComparison.{pdf,root,csv}`,
`S234_timeOnly_combinationComparison.{pdf,root,csv}`, and
`S234_nominal_combinationComparison.{pdf,root,csv}`. Their ROOT tree
**`comparisonResponse`** retains each plotted integer count and CP interval.
Each response panel lists its own `Npass(8 PE)/D`; missing 8 PE or empty
populations are NA. Inefficiency annotations use **pass**, not fail, as the
numerator. Histogram-only panels state N/A when no matching S1 candidate
population exists; quality scans include cut/bin-specific count tables.

`combinationComparison.root` contains **`denominatorComparison`** (sparse
mismatching event rows, one per event/analysis) and **`denominatorTotals`**
(all-event sums, including omitted equal-count events).
`combinationComparison.csv`, `combinationComparison_totals.csv` and
`combinationComparison.txt` contain corresponding event rows, reconciled
totals and policy explanations. Rows report run/subrun/event, raw tuples,
pre-quality merged components, final unique and nominal-matched tuples, with
signed differences. Every any-stage mismatch is also printed after the loop,
sorted by run/subrun/event/analysis, including zero-versus-nonzero counts,
regardless of S1 response or `WRITE_DEBUG_FAILS`. Per-slot aggregate response
counters and multiplicities avoid storing all-threshold candidate records for
new modes; only mismatching event summaries are retained.
For S23 there is no additional quality stage: `final_unique` duplicates
`merged_components`, and `matched_all` duplicates `raw_all`.

Example (ROOT and CLHEP development environment required):

```bash
cd /home/runner/work/singleElectron/singleElectron
g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
    src/efficiencyMTMulti.cc $(root-config --libs) -lROOTDataFrame \
    -o /tmp/efficiencyMTMulti
# Run from a directory containing ntuples125026.txt, listing your ROOT input files:
/tmp/efficiencyMTMulti
g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
    tests/efficiencyMTMulti_combinations_test.cc $(root-config --libs) \
    -lROOTDataFrame -o /tmp/efficiency_combinations_test
/tmp/efficiency_combinations_test
```

`main()` now parses the existing options (`--help` lists them); with no
arguments the behaviour and output directory are unchanged. These options feed
**only** the diagnostic below and never change the nominal S234 selection or
S1 association. No dataset denominator differences can be reported until the
analysis is run on that dataset.

### S234 nearest-S1 timing and window-gain diagnostics

These **diagnostics do not change selection, S1 association, existing efficiency
counts, or existing output columns**. Their reference is every valid,
unambiguous merged S234 component (exactly one S2/S3/S4 coincidence, finite valid
geometry), **before** the nominal distance cut and configured track-quality
cuts. `all_reference` includes candidates outside 100 mm;
`nominal_le100mm` is its inclusive S3-residual `<=100 mm` subset.

For each reference candidate, finite reconstructed S1 times are searched within
the **same event**, without a PE cut:

```text
dtMin = tS1 - tMin                 dtMax = tS1 - tMax
requiredWindow = max(abs(dtMin), abs(dtMax))
midpointOffset = tS1 - (tMin + tMax)/2
```

“Nearest” minimizes `requiredWindow`; exact ties keep the first S1 in input-cache
order. Metrics use double arithmetic; candidate endpoints and S1 finite/existence
flags are explicit. Missing/nonfinite times have invalid metrics, NaNs and
nearest index `-1`, never a fabricated zero. This temporal proximity is **not
proof that S1 and S234 belong to the same physical track**.
New nearest/failure candidate CSVs and ROOT trees include `currentlyCompatible`,
explicitly `response.timeCompatibleS1 > 0`, alongside the existing-compatible count.

| New output | Contents |
|---|---|
| `S234_nearestS1Timing.{csv,root,txt,pdf}` | All reference candidates in CSV/tree, including currently compatible ones; ROOT tree `nearestS1Candidates` contains endpoint times, member hit indices, nearest time/cache index, signed/absolute endpoint differences, required window, midpoint offset, validity flags, and existing S1 counts. PDF shows the timing-failing histograms for both populations. |
| `S234_timeWindowGain.{csv,root,txt,pdf}` | Candidate-level timing-only counts and cumulative fractions at current `MAX_TIME_DIFF_S1` (50), 60, 75, 100, 150, 200, 300 ns, separately for both populations. ROOT tree `timeWindowGain`, graphs `combined_OR_<population>`, and PDF gain curves. |
| `S234_timingFailures.{csv,root,txt}` | Detailed dump of **all currently timing-failing reference candidates**, including outside nominal, independent of `WRITE_DEBUG_FAILS`; ROOT trees `timingFailures` and `coincidences`. |
| `S234_timingFailureCoincidences.csv` | All reconstructed coincidences in each dumped event, not just S1 or candidate members; joined to candidate rows by `(run,subrun,event)`. |

The gain denominator is **existing `response.timeCompatibleS1 == 0`**, including
no reconstructed S1, no finite S1, and invalid candidate-time cases.
`combined_OR_recovered` counts candidates gaining **at least one
timing-compatible S1**, independent of PE or readout side. There are no
counterfactual side or PE efficiency definitions. Fractions divide by the full failing denominator, not just
finite-nearest candidates; empty denominators produce NaN and empty graphs.
Windows use the unchanged legacy float endpoint comparisons, inclusive at both
endpoints. Diagnostic nearest metrics use double arithmetic. At rounding
boundaries a double required window can exceed 50 while the legacy float
subtraction rounds to 50 and accepts the S1; scan response flags, not double
metrics, determine gains. Consequently the current-window gain is always zero
among existing float-rule timing failures.
These are cumulative, correlated candidate counts, not independent event
efficiencies or projected physical tracking efficiencies.

ROOT nearest-file histograms `requiredWindow_<population>` and
`midpointOffset_<population>` describe the **currently failing** candidates
with valid nearest metrics, over `[0,300)` and `[-300,300)` ns. Under/overflow is
retained and reported in gain CSV/ROOT and nearest TXT, alongside beyond-300,
missing-S1, nonfinite-S1, and invalid-candidate counts. `W=300` is accepted in
the scan but lies in required-window histogram overflow. Missing S1 and
nonfinite-only S1 counts are disjoint; invalid candidate time can overlap
either, and total invalid-nearest is `denominator - valid_nearest`.
Every new PDF page visibly states that these are diagnostics only and temporal
proximity is not proof of the same physical track; ROOT histogram/graph titles
carry the same caveats.

The detailed candidate CSV/TXT includes endpoint times, nearest metrics,
nominal membership, candidate member indices, and combined-OR timing-only gains
for every window. The ROOT `combinedORTimingAtWindow` array uses the seven-window order above.
`candidateIndex` is the zero-based **built-component** index within the event;
`nominalCandidateIndex` preserves the existing nominal-only index (`-1`
outside nominal). Event coincidences are dumped once per event, with their
original hit-vector index, sector, start/end/average time, total PE, position,
per-layer PE, all layer-side PE, number of hits/layers, and angle. TXT
includes field-name legends for candidate and coincidence rows, and explicitly
marks no-S1 and no-finite-S1 cases. Raw hit values are unsanitized. Only events
having a timing-failing reference candidate retain a shared full `Hits` copy;
all calculations are event-local and writers run after the event loop, before
diagnostic records are cleared.

Focused synthetic check (ROOT/CLHEP development environment; no input data):

```bash
mkdir -p run_dir
g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
    tests/efficiencyMTMulti_timeWindow_test.cc $(root-config --libs) \
    -lROOTDataFrame -lCLHEP -o run_dir/efficiency_time_window_test
run_dir/efficiency_time_window_test
```

### S234 failure composition versus track-quality selection

This extends the composition-vs-cut implementation from task
`fdb9d1f6-83d7-4f84-8ce8-b7cd5f363e4a` (merged in PR #17); it reuses its
reference population, failure categories, and candidate/event counting.
For the inclusive joint selection **free-slope RMS <= 1.5 ns AND distance
<= 300 mm**, run:

```bash
/tmp/efficiencyMTMulti --free-rms 1.5 --distance-mm 300 --output-dir /tmp/joint-plots
```

Both cuts accept arbitrary finite nonnegative values, including zero; a
nonempty output path is required after `--output-dir`. Invalid/nonfinite timing
fits fail an RMS cut. No weighted-fit axes are needed for these two cuts.
The joint sample is the `cutflow / spatial_plus_free_rms` point, not the
nominal S234 sample (which still uses 100 mm).

At 8 PE (`FAILURE_COMPOSITION_PE`), `efficiencyMTMulti.cc` shows how the
**composition of S1-veto failures** changes as spatial track quality tightens.
It runs inside `aggregateDiagnostics()` before `slotDiagnostics` is cleared. It
uses only the per-component `CandidateDiagnostic` records, which exist for
every built S234 component regardless of `WRITE_DEBUG_FAILS`. It does **not**
use `FailureDetails`, which has nominal failures only and no S1 hits.

- **Reference (no additional cuts):** valid, unambiguous S234 merged
  components. Each has exactly one S2/S3/S4 hit, finite positions, distinct
  S2/S4 positions and a finite S3 residual. The reference is taken **before**
  the nominal 100 mm cut and any timing cut. Ambiguous, invalid-coordinate,
  degenerate (S2 = S4) and invalid-residual components are excluded and
  counted in the notes. S23 is **out of scope**: two-point tracks have no
  three-point spatial quality, so it is listed as *not applicable*.
- **Independent cumulative spatial scans** each start at `none` and then go
  from loosest to tightest. Each point is a subset of the previous point,
  which is checked at run time.
  - `weighted_chi2ndof`: coordinate-uncertainty-weighted line-fit chi2/ndof
    (ndof = 2), with points `S234_WEIGHTED_CHI2NDOF_SCAN` = 1000, 100, 50, 20,
    10, 5, 3, 2, 1 and 0.5. It is available **only** when
    `--s2-long-axis --s3-long-axis --s4-long-axis` are all given. The fit
    assumes the `BAR_SIGMA_TRANS_MM` = 10 mm and `BAR_SIGMA_LONG_MM` = 137 mm
    resolutions. Without the axes the scan is reported as **UNAVAILABLE** and
    nothing is substituted for it.
  - `legacy_residual_mm`: the separately labelled legacy unweighted scan of
    S3 distance from the S2/S4 line, using `S234_DISTANCE_SCAN_MM`.
  - `legacy_unweighted_q_mm2`: the separately labelled legacy unweighted
    line-fit Q, using `S234_LINE_FIT_Q_SCAN_MM2`. A component with an invalid
    Q fails every cut.
- **Joint scans** use the same reference and counters:
  - `distance_free_rms`: holds `--free-rms` fixed and scans distance, without
    weighted or delta-RMS cuts. Its first point applies only the RMS cut.
  - `spatial_free_rms`: holds the configured spatial cuts fixed and scans
    free-slope RMS, without a delta-RMS cut. Its first point applies only the
    spatial cuts.

  These scans use the existing distance/RMS grids, insert the exact requested
  cut values if off-grid, and deduplicate and sort from loosest to tightest.
  They are unavailable unless their fixed cut is configured. Retention always
  uses the original reference, not the fixed-cut starting population.
- **Staged combined cutflow** (`cutflow`), built only from configured options:
  1. `none`;
  2. `spatial` (`--spatial-chi2-ndof`, which requires a valid weighted fit,
     AND/OR `--distance-mm`);
  3. `spatial_plus_free_rms` (adds `--free-rms`);
  4. `spatial_plus_timing_delta` (adds `--delta-rms`, which requires a valid
     fixed-speed fit).

  No timing cut is assumed. Stages that are not configured are NA and are not
  plotted. The scan points are diagnostic choices, not validated working
  points.
- **Categories** (exclusive), using each side's own response:
  - `no_s1_coincidence`;
  - `no_time_compatible_s1`;
  - `insufficient_layers_above_threshold`.

  The side columns are `combined_OR`, `side0` and `side1`. For example, a
  component can pass `side0` while failing `side1` as insufficient.
- **Fractions:**
  - **composition** = N_category / N_failed *at that selection*. The three
    fractions sum to 1.
  - **inefficiency** = N_failed / N_selected.
  - **absolute category rate** = N_category / N_selected; these sum to
    inefficiency, not 1. This is a fraction of the selected population, not
    a rate per unit time or a fraction of the original reference.
  - **retention** = N_selected / N_reference.

  Each fraction has a pointwise 68.27% Clopper-Pearson (kFCP) interval, and
  the three category fractions are correlated. An empty denominator is NA and
  is not plotted.
- **Candidate versus event level:** the candidate level counts each selected
  component once. The event level groups by `(run, subrun, event)`:
  - An event is selected if at least one of its components is selected.
  - It **fails** a side only if none of its selected components passes that
    side. An event with one passing and one failing component is a pass and
    is excluded from the event-failure denominator.
  - The event category is "no S1" if the event has no S1 coincidence. If it
    has one but no selected component has a time-compatible S1, the category
    is "no time-compatible S1". Otherwise it is "insufficient layers".
  - Candidate and event counts are stored in separate rows.

Artifacts (in `--output-dir`, default `PLOT_DIR`):

| File | What it contains |
|---|---|
| `S234_failureComposition.csv` | Integer counts and full-precision fractions, one row per scan/point/level/side. |
| `S234_failureComposition.txt` | Notes and a table rounded to five significant figures. |
| `S234_failureComposition_availability.csv` | Which scans are available or not applicable, and why. |
| `S234_failureComposition.root` | Trees `failureComposition`, `scanAvailability` and `reference`, plus `TGraphAsymmErrors` named `frac_*`, `rate_*`, `inefficiency_*` and `retention_*`. Category rates and their CP bounds are in `rate`, `rateLow`, `rateHigh` arrays, in failure-category order; CSV appends matching `rate_*` columns. |
| `S234_failureComposition_{candidate,event}_{combined_OR,side0,side1}.pdf` | Notes, then for each scan a page with failure composition, absolute category rates, and inefficiency/retention panels, followed by integer-count tables. |

Synthetic test (no data needed):

```bash
g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
    tests/efficiencyMTMulti_failureComposition_test.cc $(root-config --libs) \
    -lROOTDataFrame -o /tmp/efficiency_failure_composition_test
/tmp/efficiency_failure_composition_test
```

## Running the main program: truthPDGEventWide_all

Binary location (after compile):
- `run_dir/truthPDGEventWide_all` (or simply `./truthPDGEventWide_all` if your shell PATH or current dir is set accordingly while in `run_dir`)

Purpose:
- `truthPDGEventWide_all` builds a ROOT `TChain` from a plain text file listing input ROOT files, wraps it in a `ROOT::RDataFrame`, constructs an `EventWide` object that defines transformations and filters, and then snapshots selected columns into an output tree and (optionally) fills histograms.

Typical invocation (examples provided):
```
./truthPDGEventWide_all ../trkana_files/aw_files/CosmicCRYSignalAllOnSpillTriggered_MDC2020aw_perfect.txt CRY_test.root SU2020b
```

Arguments (positional):
1. `<input_list>` — path to a plain text file. Each non-empty line should be the path to a ROOT file to add to the TChain (the program uses `TChain chain("EventNtuple/ntuple");`).
2. `<output_name>` — short label used in output file names (e.g., `CRY_test.root` in example is used to build prefixes).
3. `<selection>` — name of a selection (e.g., `SU2020b`, `standard`) that is used to read a JSON file of cuts from the `cuts/` folder (see below).

Defaults / other behavior used in the code:
- The program sets `track_Type = "electron"` by default (change the source if you want different behavior).
- `crvTimeSelection` is set to `"dt150"` (this controls CRV time-window handling inside `EventWide`).
- The program writes outputs into `../output_dir` by default (relative to the run directory).

What gets produced:
- Snapshotted trees with a set of branches defined in `EventWide` (e.g., `trkfit_mom_R`, `trkfit_time`, `t0err`, `nactive`, `lh_maxr`, `calo_E`, `calo_dt`, etc.)
- Optionally: histograms (the code has an `ifHist` flag you can enable in the source before building to create histogram ROOT files).
- Output file prefixes include the selection and `output_name` argument so you can run many configurations in the same output directory.

---

## Example runs

1. Example with selection `SU2020b` (applies cuts defined in `cuts/SU2020b.json`):
   ```
   ./truthPDGEventWide_all ../trkana_files/aw_files/CosmicCRYSignalAllOnSpillTriggered_MDC2020aw_perfect.txt CRY_test.root SU2020b
   ```

2. Example with selection `none` (no cuts applied):
   ```
   ./truthPDGEventWide_all ../trkana_files/aw_files/CosmicCRYSignalAllOnSpillTriggered_MDC2020aw_perfect.txt CRY_test_noCuts.root none
   ```
   - Selection name `none` points the program to `../cuts/none.json`. In the intended `none.json` the cut values should be set so that all values pass (i.e., bounds set to extremes), except `t0err` which is set to a very large value to exclude only clearly extraneous/invalid t0err entries. Example `none.json` keys:
     - cut_demfit_t0_min: very small (or negative large)
     - cut_demfit_t0_max: very large
     - cut_t0err: very large (so the one required safety cut keeps out-only invalid t0err)
     - cut_nactive, cut_lh_maxr_min/max, cut_d0, etc.: set to permissive values so they don't reject valid entries
   - Using `none` is useful when you want to produce output trees/histograms without applying tight selection logic, e.g. for debugging, coverage studies, or N-1 studies.

---

## How EventWide works (overview)

- The `EventWide` class accepts a shared_ptr to a `ROOT::RDF::RNode` (the initial RDataFrame node), a `track_Type` (e.g., `"electron"`), a `selection` (used to read JSON cut parameters), and a `crvTimeSelection`.
- It builds a pipeline of RDataFrame transformations and filters. Key steps:
  - Read selection cut values from JSON files under `cuts/<selection>.json`. The JSON should contain fields like `cut_nactive`, `cut_demfit_t0_min`, `cut_lh_maxr_min`, etc. `EventWide` defines these cuts into the RDataFrame as constants.
  - Define `tracksEvent` objects via `makeTrackEvent(...)` helper routines (these create `mu2e::TrackEvent` objects that aggregate per-track and per-event information).
  - Filters are applied progressively (e.g., upstream checks, trk pid selection, trkquality, time, CRV veto checks, momentum windows, N-1 plots nodes).
  - New columns (e.g., `trkfit_mom_R`, `trkfit_time`, `nactive`, `nhits`, `lh_maxr`, `calo_E`, `calo_dt`, `mc_p_difference`, `momres`, etc.) are defined from `TrackEvent` data and used for snapshots / histograms.

- `EventWide` exposes multiple RDataFrame nodes (members) for different stages:
  - Examples: `df_var_defn`, `df_lh_maxr`, `df_pass_momR`, `df_pass_signal_momR`, and several `df_Nmin1_*` nodes for N-1 studies.
- The main program chooses which RDataFrame node to snapshot (e.g., `dataFrameMap["all"] = &EventWide::df_lh_maxr;` and then calls `(a.*(dataFrameMap["all"]))->Snapshot(...)`).

---

## Cuts system

- Cuts live in JSON files under `cuts/`. The program constructs the JSON path as:
  ```
  ../cuts/<selection>.json
  ```
  where `<selection>` is the argument passed to `truthPDGEventWide_all`.
- Each JSON defines numeric cut values referenced by `EventWide` (e.g., `cut_nactive`, `cut_demfit_t0_min`, `cut_lh_maxr_min`, `cut_trkpid`, etc.).
- For selection `none` provide `cuts/none.json` with permissive bounds (and a large `cut_t0err`) so the pipeline effectively applies no physics selection but still protects against invalid t0err values.
- Edit or add JSON files to define different selection strategies. Ensure JSON keys match those expected in `EventWide`.

---

## Example workflow

1. Build:
   ```
   ./compile_mu2e.sh
   cd run_dir
   ```
2. Run the program (example with no cuts):
   ```
   ./truthPDGEventWide_all ../trkana_files/aw_files/CosmicCRYSignalAllOnSpillTriggered_MDC2020aw_perfect.txt CRY_test_noCuts.root none
   ```
3. Inspect output in `../output_dir` (relative to where `truthPDGEventWide_all` writes). Look for snapshot tree files and any histogram outputs you enabled.

---

## Tips & troubleshooting

- If the program fails to find ROOT symbols at runtime, verify `LD_LIBRARY_PATH` includes your ROOT `lib` directory. The compile script will try to add spack library dirs when possible.
- If CMake cannot locate dependencies, set `CMAKE_PREFIX_PATH` to the prefixes of your installed packages or `spack load` the packages before running the compile script.
- If you want to enable histogram writing, edit `truthPDGEventWide_all.cc` and change `ifHist` to `true` (or expose it as a runtime option).
- The `EventWide` constructor prints the cut values it reads on startup — confirm these prints to ensure your selection JSON was loaded correctly.

## S1234 coincidence multiplicity diagnostics

`efficiencyMTMulti` also writes separate `S1234_noTrkQual_multiplicity` and
`S1234_trkQual_multiplicity` families:

- **All combinations:** distinct `(S1,S2,S3,S4)` hit-index tuples. Start with the
  existing time-compatible S234 tuples, then associate every finite S1 time
  within `MAX_TIME_DIFF_S1` (50) of **both** tuple time endpoints, inclusive.
  There is **no S1 PE threshold**; different S1 indices remain distinct.
- **Unique:** connected components of those quadruples, using shared indices
  in the same sector **OR** corresponding-sector times within the existing
  S234 merge window (25), transitively across all four sectors. Components
  partition the raw tuples exactly; they are **not independent physical-track
  truth**, and S1234 counts are **not S1 veto-efficiency denominators**.
- `noTrkQual` has no geometry/fit/quality requirement. `trkQual` filters the
  underlying **S234 tuples before S1 association and merging**, using the existing
  configured predicate: finite nondegenerate geometry and all active cuts ANDed.
  With no explicit quality cuts, the default distance is <=100 mm. Explicit
  cuts replace that default: e.g. `--distance-mm 300 --free-rms 1.5` does not
  secretly retain the nominal 100 mm cut. A weighted spatial cut requires all
  three explicit long axes; axes are never inferred.

Each family writes an all-versus-unique overlay PDF, notes `.txt`, integer
bin-count `.csv`, per-event `_events.csv`, and `.root` with histograms
`allCombinations`/`uniqueComponents` and integer trees `binCounts`/`eventCounts`.
Every input event contributes, including multiplicity zero. Visible histogram
bins are 0..19; ROOT overflow and CSV rows marked `overflow=1` (multiplicity 20)
contain **all multiplicities >=20**. Event rows retain exact uncapped counts,
`run/subrun/event`, and `allMinusUnique`. Existing S23/S234 counters and veto
denominators are unchanged.

Example invocation (using the existing input file-list configuration):

```bash
./run_dir/efficiencyMTMulti --distance-mm 300 --free-rms 1.5 \
    --output-dir plots/efficiency
```

Focused synthetic tests (ROOT/CLHEP development environment, no input data required):

```bash
g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
    tests/efficiencyMTMulti_s1234_test.cc $(root-config --libs) \
    -lROOTDataFrame -o run_dir/efficiency_s1234_test
./run_dir/efficiency_s1234_test

g++ -std=c++20 -O1 $(root-config --cflags) -Isrc \
    tests/efficiencyMTMulti_veto_test.cc $(root-config --libs) \
    -lROOTDataFrame -o run_dir/efficiency_veto_test
./run_dir/efficiency_veto_test
```
