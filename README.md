# singleElectron

ROOT RDataFrame tools for Mu2e EventNtuple data. The analysis retains its
`mu2e::TrackEvent` representation and uses the EventNtuple and Offline data
types. `Mu2eEvtAna::Track_t` accessors provide derived track quantities such
as front-surface D0 and tan dip.

## Build

Build from a muse work directory containing `Mu2eEvtAna`, `EventNtuple`, and
this repository as sibling directories:

```bash
mu2einit
muse setup
muse build -j8
```

The `src/SConscript` builds the analysis library, its ROOT dictionary, and the
three executables. Build products are managed by muse; rerun `muse build -j8`
after source changes. The selected Mu2e release must provide ROOT with
RDataFrame, EventNtuple, Offline, CLHEP, and TBB.
The executables load the EventNtuple and singleElectron ROOT dictionaries from
the muse environment.

## Run

After `muse setup`, the build's `bin` directories are on `PATH`. Run the
analysis from `singleElectron/run_dir`, because it looks for selections in
`../cuts` and writes ROOT output to `../output_dir`:

```bash
mkdir -p singleElectron/run_dir singleElectron/output_dir
cd singleElectron/run_dir
truthPDGEventWide_all_2025 \
  ../trkana_files/MDC2025au_best_v1_1/CeMLeadingLogMix1BB_MDC2025au_best_v1_1.txt \
  CeMLeadingLogMix1BB_MDC2025au_best_v1_1_test.txt \
  selections_cutflow_style_cut75_old none
```

The output tree has filters applied up to the CRV veto; apply the veto using
`min_dT` and the track entrance time. The cutflow is written in `run_dir`.
Cut configurations use the format of
`cuts/selections_cutflow_style_cut75_old.json`.

`lh_d0` now uses `Track_t::D0Front()`: for loop-helix fits it is signed
(`maxr - 2*abs(rad)`), rather than the previous unsigned `LoopHelixInfo::d0`.
Selections using `lh_d0` may therefore change.

Track candidates require at least one MC segment at the tracker front, in
addition to a reconstructed front segment with loop-helix parameters.
Candidates without a front MC segment are excluded.
