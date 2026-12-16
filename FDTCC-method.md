# Fast double-difference cross-correlation (FDTCC)

Original implementation: Min Liu and Miao Zhang.

FDTCC2 revision: Miao Zhang, with assistance from Codex.

FDTCC measures phase differential travel times between selected earthquake pairs. The output can be used by hypoDD, GrowClust and other compatible relocation programs. The C kernel reads binary SAC and MiniSEED 2 windows directly into memory.

## Detailed changes from the original version

The comparison below uses the original GitHub version at [commit 86b4992](https://github.com/MinLiu19/FDTCC/tree/86b49929fadf82f9fd6a1c7b9b584d4a9da7697a).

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

## Parameters

```text
-F: 0 = daily recordings; 1 = event-cut recordings
-B: low/high bandpass corners in Hz; -1/-1 disables filtering
-C: three 0/1 switches for explicit event.sel, dt.ct and phase.dat paths
-W: P-before/P-after/P-max-shift/S-before/S-after/S-max-shift (seconds)
-D: sample interval/minimum correlation/minimum SNR/maximum absolute differential time
-G: horizontal range (degrees)/depth range (km)/distance step (degrees)/depth step (km)
```

All numeric inputs must be finite. Filter corners must lie strictly between zero and Nyquist and be ordered. The sample interval must match the waveform data. Event pairs are matched by catalog ID, including sparse IDs. A duplicate catalog ID, unknown pair ID, ambiguous station, conflicting phase pick or invalid travel-time grid is an error.

## Component selection

P uses the shared Z component. S uses both E and N if shared by the two events; otherwise it uses the one shared horizontal; otherwise it uses shared Z at the S pick. With no shared component, the S measurement is omitted. Missing coverage, gaps and incompatible records make the affected component unavailable.

For E+N, compute each component's normalized signed correlation, average the two correlations at each lag, and select the largest absolute average. Single-component S and P select the largest absolute normalized correlation. The reported coefficient is nonnegative, so opposite waveform polarity can still produce a strong measurement. Both endpoints of the permitted lag search are included. The S-P separation may shorten the P-after or S-before window to limit phase contamination.

The component-selection priority is based on availability, before SNR rejection. A selected horizontal with undefined or insufficient SNR rejects the S measurement; Z is not substituted merely to bypass that failed SNR check.

## SNR and filtering

Each selected component must have positive finite noise power and finite signal power. With E+N, each event must pass the threshold on the mean of its two component SNRs. A single component uses its own SNR. Empty noise/signal windows and zero noise power reject the affected measurement. Individual zero-valued samples are allowed.

With filtering enabled, each padded window is demeaned, detrended and tapered. A two-pole, one-pass Butterworth filter supplies SNR samples, avoiding backward ringing into the pre-arrival noise. A four-pole, two-pass Butterworth filter supplies correlation samples. The SAC DSP library implements these filters for both input formats.

## Timing and data integrity

MiniSEED uses the record UTC timestamps. A SAC cut unique to one event and carrying an origin marker starts at the catalog origin plus `B - O` (`event_relative`). The reader groups files by device and inode, so linking one file into multiple event folders works the same way as linking a directory.

Daily and shared SAC recordings and cuts without an origin marker use the SAC reference time plus `B` (`utc`). If all six SAC NZ fields are undefined and `B` and `O` are available, the legacy daily or shared start is midnight of the reference date plus `B - O` (`midnight_relative`). Incomplete clocks are rejected when UTC timing is required. Use absolute UTC for files covering multiple dates. The report counts physical SAC files under each timing rule.

Absolute daily pick times and window bounds use double precision. When the requested interval rounds to the exact SAC `DELTA` value in float32, the reader uses the requested interval at full precision to avoid accumulating roundoff. FDTCC uses the recorded samples directly, without resampling, response removal or rotation.

Source segments must share one sample grid and sample rate for each channel. Identical overlaps are accepted and conflicting overlaps are errors. Gaps remain gaps, and every padded window requires complete coverage. Waveform values are represented as float32 for the C/DSP calculations. The reader validates SAC samples in blocks and checks floating-point MiniSEED record payloads for nonfinite values or overflow during indexing. It decodes compressed samples on demand, so a successful run does not certify unused compressed records.

## Memory and diagnostics

The SAC reader seeks to the first requested sample after the binary header. The MiniSEED 2 index stores a byte offset and cumulative sample count per selected record (16 bytes of array payload), plus metadata for each continuous run. The reader locates the first record by binary search and caches up to 8 MiB or 2,048 decoded records in RAM. Cache eviction can cause a record to be decoded again. No second waveform representation or index is written to disk.

Python maps the inputs to a sorted list of channel names and continuous spans. A native MiniSEED scanner validates headers with the libmseed supplied by ObsPy 1.4.2 and passes offsets and sample counts to Python in groups of up to 256 records. The worker checks the library data layout before using it. The kernel borrows these arrays once per run. Up to 32 read-only descriptors stay open for reuse. Positional reads allow concurrent access to different windows in a file.

The native reader converts uniform integer and floating-point MiniSEED records directly. Compressed records and runs that change encoding, byte order or payload offset use libmseed. Its shared decoder state requires a lock. Reads and filtering can proceed in parallel. A failed read or decode of an indexed window stops publication of the two outputs.

The kernel groups consecutive pairs into batches, retaining the padded P and S windows of active events. It loads S on Z only where a pair has no shared horizontal. It evaluates independent lags together while retaining the original sample order within each sum and the original lag order for ties. Threads validate and format results into bounded buffers. The kernel writes the blocks in input order and counts accepted measurements as it goes.

`FDTCC_WINDOW_MIB` targets the arrival storage, allowing at least one complete pair. The estimate combines peak worker RSS through indexing with planned kernel allocations and the record cache allowance. Actual RSS depends on the allocator, libraries, thread count and waveform coverage. See `memory.peak_worker_rss_bytes` for the measured worker peak and `batches` for the number of batches.

The standard `dt.cc` format is unchanged. Unless `FDTCC_MEASUREMENTS=0`, the JSON `measurements` array follows the same order, excluding pair headers. Each entry includes the two event IDs, station, phase, components (`Z`, `E`, `N` or `EN`) and `snr1` and `snr2` in event order. Each SNR is a linear ratio of mean signal power to mean noise power. For `EN` it is the arithmetic mean of the two component ratios for that event.

Each station and phase of a pair is either accepted or counted once under `rejections.P` or `rejections.S`. The first failing check determines the reason, in order of shared coverage, defined SNR, SNR threshold, phase order, correlation energy, differential-time limit and correlation threshold. `window_rejections` counts individual window requests and can vary with the batch size even when the scientific results are identical.

## Reproducible comparisons

Hold catalogs, observed picks, candidate pairs, travel-time tables and parameters fixed when comparing input readers or versions. Changes to an upstream locator or arrival ordering can change downstream relocation membership independently of waveform format. The bundled reference `Demo/dt.cc` is reproduced byte for byte by the direct MiniSEED demo.

See the [benchmark results](benchmarks/README.md) and [reproduction steps](benchmarks/reproduce/README.md) for controlled comparisons with the original SAC code. After [installation](INSTALL.md), use the active environment to check both formats.

```sh
make -C src
python Demo/runFDTCC.py --mode 1 --threads 4 --output-dir demo-output/event
cmp Demo/dt.cc demo-output/event/dt.cc
python tests/test_release.py
python tests/s_components.py --format mseed
python tests/s_components.py --format sac
```

## Citation

If using FDTCC in research, cite:

- Multistage Nucleation of the 2021 Yangbi MS 6.4 Earthquake and Its Foreshocks. Journal of Geophysical Research: Solid Earth (2022). https://doi.org/10.1029/2022JB024091
- Investigation of the 2013 Eryuan, Yunnan, China MS 5.5 Earthquake Sequence: Aftershock Migration, Seismogenic Structure and Hazard Implication. Tectonophysics (2022). https://doi.org/10.1016/j.tecto.2022.229445

For the LOC-FLOW workflow: LOC-FLOW: An End-to-End Machine-Learning-Based High-Precision Earthquake Location Workflow. Seismological Research Letters (2022). https://doi.org/10.1785/0220220019
