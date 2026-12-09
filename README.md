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

## Run

From the muse work directory, run the executables under
`build/<build-stub>/singleElectron/bin`. The main analysis accepts an input
file list, output name, selection, and cut configuration, for example:
`truthPDGEventWide_all_2025 <input-list> <output-name> <selection> <cuts>`.
It writes cutflow output in the current directory and expects `output_dir` to
exist for ROOT output.
