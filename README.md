# FDTCC2

FDTCC computes waveform cross-correlation differential times for earthquake relocation. It detects **binary SAC and MiniSEED 2** automatically. You can use either format or mix them in one run. The native C reader loads the required windows directly from your recordings.

## Versions and authorship

The original FDTCC implementation was developed by **Min Liu and Miao Zhang**. It processes SAC waveforms and is available in the [original repository](https://github.com/MinLiu19/FDTCC). The pre-update version of this repository is preserved at [commit 86b4992](https://github.com/Dal-mzhang/FDTCC/tree/86b49929fadf82f9fd6a1c7b9b584d4a9da7697a).

This **FDTCC2 revision was developed by Miao Zhang, with assistance from Codex** in implementation, testing and documentation. It adds direct in-memory waveform input and a Python demo, while retaining the original FDTCC method and research citations. The original license and copyright notice are preserved.

## Detailed changes from the original version

The comparison below uses the original GitHub version at [commit 86b4992](https://github.com/Dal-mzhang/FDTCC/tree/86b49929fadf82f9fd6a1c7b9b584d4a9da7697a).

| Area | Change and effect |
|---|---|
| SNR | The original code divides signal power by noise power without checking for a zero denominator. The revised kernel skips the affected phase measurement if either event has zero noise power, nonfinite signal or noise power, or an empty SNR window on a selected component. Individual zero-valued samples are allowed when the noise window still has positive total power. |
| SNR threshold for S | Each event must exceed the configured threshold. With E+N, the code uses the mean of the two component SNRs for each event. With one component, it uses that component's SNR. A failure on a selected component rejects that S measurement, including when Z is also present; Z is not substituted to bypass a failed SNR check. |
| Correlation | P and S use double-precision waveform products, reject zero-energy normalization windows and search both endpoints of the permitted lag interval. The original point count could omit the positive endpoint. |
| Catalogs and picks | Event pairs and phase picks are matched by catalog ID. Sparse IDs are supported, duplicate catalog IDs and unknown IDs in pair headers produce errors, and pick storage grows with the number of observed phases. |
| Travel times | The code checks the table dimensions and spacing against the supplied grid parameters, indexes the actual grid, and reports out-of-range lookups. It also handles REAL tables whose first distance node is one grid step from zero. |
| Waveform input and filtering | SAC and MiniSEED share sample interval and coverage checks. A gap or missing edge sample in the padded window makes the affected component unavailable. The taper handles short traces for which its rounded taper length is zero. |
| Daily timing | Absolute daily pick times and window bounds use double precision. Sample offsets are computed relative to the UTC start of each trace. |
| Command line and build | The revision checks input records, option arguments and dimensions. The Makefile supports configurable compiler, SAC DSP and OpenMP settings, including Apple Clang with Homebrew libomp, and creates the library output directory during the build. |

### Separate filters for SNR and cross-correlation

With bandpass filtering enabled, FDTCC preprocesses each P or S window once and applies two Butterworth filters with the corners specified by `-B`. A two-pole, one-pass filter supplies the samples for the signal-to-noise power ratio. This avoids backward filter ringing from the arrival entering the pre-pick noise window. A four-pole, two-pass filter supplies the samples for cross-correlation. With filtering disabled, both calculations use the original waveform samples.

For event pair 1–7, the demo's 2–8 Hz settings now retain **B918 P at a differential time of 0.0932 s and a reported correlation of 0.94**. The four previously accepted rows keep their differential times and correlations. The bundled `Demo/dt.cc` includes the additional measurement.

## Build and run

Use Python with ObsPy and NumPy, a C compiler with OpenMP, and the SAC DSP libraries for the Butterworth filters. Install the requirements together so ObsPy 1.4.2 has a compatible version of setuptools. Set `SAC_PREFIX` or `OMP_PREFIX` if your libraries are outside the default locations.

```sh
python3 -m pip install -r requirements.txt
make -C src
python3 Demo/runFDTCC.py
```

The Python demo works from any working directory. It preserves the former Bash demo's scientific parameters. The three multichannel MiniSEED files in `Demo/waveforms/20190704` contain the bundled reference recordings. Event directories `1` and `7` are directory links to that same data, so both modes share one physical waveform copy.

```sh
python3 Demo/runFDTCC.py --mode 0 --threads 4 --output-dir /tmp/fdtcc-demo
python3 Demo/runFDTCC.py --help
```

The build creates `bin/libfdtcc.dylib` on macOS or `bin/libfdtcc.so` on Linux. `bin/FDTCC` is the Python entry point. Use the interpreter that has ObsPy installed:

```sh
python3 bin/FDTCC -F1 -B2/8 -C1/1/1 -W0.2/1.0/0.3/0.5/1.5/0.5 \
  -D0.01/0.7/1/2 -G3/20/0.02/2 Demo/station.dat Demo/tt_db/ttdb.txt \
  Demo/waveforms Demo/event.sel Demo/dt.ct Demo/hypoDD.pha
```

This writes the standard `dt.cc` and a diagnostic report, `dt.cc.json`, in the working directory. FDTCC2 prepares these two outputs in a temporary directory beside the destination, links the text inputs there and replaces previous results after successful processing and output checks. It creates **no waveform copies, converted files, disk cache or on-disk index**.

## Memory and output size

FDTCC2 checks SAC samples in small blocks and seeks directly to the required windows. For MiniSEED 2, a C scanner uses the libmseed library bundled with ObsPy 1.4.2 to build an index in RAM. FDTCC2 decodes records as needed for analysis and overlap checks. The decoded record cache holds at most 8 MiB of samples or 2,048 records, whichever limit is reached first.

Python passes the validated channel map to the kernel once. OpenMP threads use independent positional reads, filter arrivals and compute correlations. The output writer checks measurements and emits them in pair order. The JSON field `waveform_reader` reports `native`. After upgrading from an earlier build, run `make -B -C src` to rebuild the library. The existing command line and dependencies still apply.

Event pairs are processed in input order. The default target for padded arrival windows is **128 MiB**. To use smaller batches and keep the JSON report compact, run

```sh
FDTCC_WINDOW_MIB=32 FDTCC_MEASUREMENTS=0 python3 Demo/runFDTCC.py --mode 0 --threads 4
```

- `FDTCC_WINDOW_MIB` accepts an integer from 1 to 65536. At least one event pair is processed at a time. The worker also needs RAM for Python, ObsPy, the catalog, picks, record index, cache and thread buffers. Smaller batches can require more reads. The console and `memory` in the report give the estimated and observed peak worker RAM. The launcher is separate.
- By default, `measurements` in `dt.cc.json` lists the selected components and both events' linear power SNRs for each accepted row in `dt.cc` order. This makes the JSON grow with the number of measurements. Set `FDTCC_MEASUREMENTS=0` to omit this list while retaining totals, rejection counts, memory and input information. Both settings produce the same `dt.cc`.
- `rejections` counts rejected station and phase measurements by reason. `window_rejections` counts missing channels, gaps and requests outside recorded coverage. These are different counts because a pair can use several windows and a batch can reread an event.

See [release checks](RELEASE_CHECKS.txt) for memory measurements and their test conditions.

## Input organization

Use the same command for both formats. The `-F` flag selects the directory layout. Place the files directly under the date or event ID.

| Mode | Example paths | Time reference |
|---|---|---|
| `-F0` daily | `waveforms/20190704/PB.B917.mseed`, `waveforms/20190704/PB.B918.EHZ.SAC` | Midnight UTC on that date |
| `-F1` event-cut | `waveforms/7/PB.B917.EHZ`, `waveforms/7/PB.B918.ms` | Origin of event 7 |

- **MiniSEED 2** uses absolute UTC timestamps and the network, station, location and channel in each record. A file can contain multiple channels.
- **Binary SAC** accepts evenly sampled time series in either byte order. FDTCC2 reads `KNETWK`, `KSTNM`, `KHOLE` and `KCMPNM`. To supply missing network, station or channel codes, use `NET.STA.CHA` or `NET.STA.CHA.sac`. Supplied codes must agree with existing fields.
- A single-event SAC cut with an origin marker starts `B - O` seconds from the catalog origin. Daily recordings, cuts without `O` and recordings shared by multiple events use the SAC reference clock plus `B`. Links to individual files and links to entire directories follow the same rule. For legacy daily or shared SAC with all six UTC fields absent, supply finite `B` and `O` representing a start `B - O` seconds after midnight. A partial clock cannot supply UTC timing. See `sac_timing` in the report to confirm which rule was used.
- Use one format and one location code per network, station and channel within each folder. For example, you can combine SAC verticals with MiniSEED horizontals. If both formats supply the same channel in one folder, FDTCC2 reports a conflict. The output file `dt.cc.json` records the detected format and SAC file count.

`event.sel` uses the hypoDD date/time format `YYYYMMDD HHMMSScc` (centiseconds), followed by latitude, longitude, depth, magnitude, horizontal error, vertical error, RMS and event ID.

- The station file uses `longitude latitude network station channel elevation_km`. The channel's first two letters select the E, N and Z component family. Station codes must be unique because phase picks identify stations without a network code.
- Conflicting sample rates, off-grid segments and conflicting overlapping samples produce errors. Identical overlaps and contiguous split records are supported.
- Gaps are kept as separate segments. A component is unavailable if its analysis window, including the one-second filter padding, intersects a gap or extends outside the recorded coverage. Missing samples are not filled with zeros or interpolated. Other valid windows remain eligible.
- Daily windows crossing midnight need actual adjacent-day samples in that date folder. Directory links can share a waveform file between folders without duplicating it.
- The requested `-D` sample interval must match the selected waveforms. FDTCC does not resample, remove instrument responses or rotate sensor axes. Prepare consistent recordings and E/N/Z orientations before correlation.
- `dt.ct` headers select the event pairs. Observed travel times in the phase file replace theoretical times; the travel-time table supplies missing picks. Additional phase-file events absent from `event.sel` are ignored. Conflicting duplicate picks are rejected.
- `-C` has three 0/1 switches for explicit catalog, pair and phase-file paths. A zero uses `event.sel`, `dt.ct` or `phase.dat` in the working directory. Supply explicit paths only for switches set to one, in that order.

See [FDTCC-method.md](FDTCC-method.md) for component selection, filtering and parameter definitions.

## Tests and compatibility

```sh
python3 tests/test_release.py --report test-results.json
python3 tests/s_components.py
python3 tests/s_components.py --format sac
```

The release suite compares SAC, MiniSEED and mixed runs in both modes against the bundled reference output. It checks both SAC byte orders, legacy timing, links, known P/S lags, midnight timing at 50–1000 Hz, STEIM1/2, INT16/32 and FLOAT32/64 encodings, polarity, gaps and overlaps, cache eviction, forced batches, report settings, invalid inputs, output preservation and parallel runs. It compares native reads with known samples, including changes of byte order or encoding within a file and truncation after indexing. The component suite checks the same 158 combinations and quality-control cases for each format.

The dual-format validation environment is macOS arm64, Python 3.12.11, ObsPy 1.4.2 and NumPy 1.26.4. Linux build rules are provided, but this revision still needs a Linux build/test run before Linux release qualification. Windows builds and MiniSEED 3 are not supported by this package.
