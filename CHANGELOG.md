# Changelog

## 2026-12-16 — Native SAC and MiniSEED 2 input

[Installation and upgrade guide](INSTALL.md) · [Benchmark results and raw data](benchmarks/README.md)

Developed by **Miao Zhang, with assistance from Codex**. The original FDTCC implementation was developed by **Min Liu and Miao Zhang**; its license and citations are retained.

### Changed

- Detect binary SAC and MiniSEED 2 automatically, including mixed folders with one format per channel. Pass the validated index to C once so OpenMP threads can load windows directly in parallel.
- Scan MiniSEED headers in C with ObsPy's bundled libmseed. Decode uniform numeric payloads directly and use libmseed for compressed and heterogeneous records. Validate SAC in bounded blocks.
- Evaluate independent correlation lags together without reordering a lag's sum. Validate and format measurements in bounded parallel blocks, preserving output order and eliminating the second pass through `dt.cc`.
- Read SAC windows by byte offset and MiniSEED records through a RAM index and bounded cache. Process consecutive event pairs in batches controlled by `FDTCC_WINDOW_MIB`. Remove intermediate arrival files and stream the two final outputs.
- Handle legacy daily SAC files with missing UTC fields and use consistent timing for recordings shared via individual file links or directory links.
- Report estimated and measured worker memory, record reads, rejected windows and rejection reasons for P and S. Include components and event SNRs in `dt.cc.json` by default. Set `FDTCC_MEASUREMENTS=0` for a compact summary. Preserve the standard `dt.cc` layout.
- Use SAC origin markers for event cuts and UTC timestamps for continuous recordings. Accept legacy `NET.STA.CHA` filenames when SAC identifiers are incomplete.
- Replace the Bash demo with `Demo/runFDTCC.py`. Daily and event examples share three physical multichannel MiniSEED files.
- Use double-precision daily pick times and window bounds to correct late-day rounding at higher sample rates.
- Validate flags, metadata, travel-time tables, location codes, overlaps, sample grids and sample intervals before publishing output.
- Require complete padded window coverage; gaps and missing edge samples make that component unavailable.
- Preserve prior `dt.cc` on rejected runs, and write processing details to `dt.cc.json` on successful runs.
- Extend S correlation to shared E+N, one shared horizontal, or shared Z, with pair-specific component selection.
- Reject measurements with undefined SNR, zero-energy correlation windows or empty SNR windows; each event must independently pass the configured SNR threshold.
- Use double-precision waveform products and restore the positive lag-search endpoint.
- Match events and picks by catalog ID, use dynamically growing pick storage, and validate travel-time grid spacing, dimensions and lookup bounds.
- Use a two-pole, one-pass Butterworth filter for SNR and a four-pole, two-pass Butterworth filter for correlation, with the same `-B` corners.
- Guard the taper against a rounded zero-length taper on short traces.
- Retain B918 P for demo pair 1–7 at 0.0932 s and correlation 0.94; the four original reference measurements are unchanged.

The [detailed comparison in the README](README.md#detailed-changes-from-the-original-version) describes the changes and their effects.

### Validation

- The native reader suite covers 110 release checks and 158 component cases per format on macOS arm64. See [release checks](RELEASE_CHECKS.txt) for the timings, build details and limits of the comparison.
- Earlier validation of the MiniSEED revision included 540 synthetic native C-kernel cases under AddressSanitizer and UndefinedBehaviorSanitizer with leak detection disabled.
- Both demo modes reproduce the bundled reference `dt.cc` byte for byte.
- A previous full-day smoke test read 24 unmodified FDSN MiniSEED files.
- Linux build rules are included; Linux qualification remains outstanding. MiniSEED 3 and Windows builds are not supported by this package.

### Dependencies

Python with ObsPy and NumPy, OpenMP, and the existing SAC DSP libraries for Butterworth filtering. The requirements constrain setuptools to provide `pkg_resources` for ObsPy 1.4.2.
