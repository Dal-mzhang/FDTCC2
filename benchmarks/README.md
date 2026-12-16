# FDTCC2 benchmarks

16 December 2026 · macOS 14.3 arm64 · Apple Clang 15 · Python 3.12.11 · ObsPy 1.4.2

On the 30,000-pair synthetic day, the native reader and correlation optimizations gave a **4.20× speedup for SAC and 4.26× for MiniSEED 2** over the previous dual-format build. All 150,000 measurements matched. In a separate fixed-time control with identical output across programs, native SAC took 36% less time and native MiniSEED took 15% less time than the original SAC program. The original was faster on some smaller jobs.

| Implementation | Source used in the comparison |
|---|---|
| Original FDTCC | [MinLiu19/FDTCC at 86b4992](https://github.com/MinLiu19/FDTCC/tree/86b49929fadf82f9fd6a1c7b9b584d4a9da7697a) |
| Previous FDTCC2 | [Dual-format reader at 70df2ed](https://github.com/Dal-mzhang/FDTCC2/tree/70df2ed09e790761d9b820aa5bf5c42a9c553ee8) |
| Native FDTCC2 | [Accelerated reader and kernel at 40e961e](https://github.com/Dal-mzhang/FDTCC2/tree/40e961eb063b4f5650051399eb0f00bb69926899) |

[Reproduce the runs](reproduce/README.md) · [Raw trials](trials.csv) · [Summary](summary.csv) · [Speed ratios](comparison.csv) · [Output agreement](agreement.csv) · [Verification log](checks.log)

## Elapsed time

Median wall-clock seconds over three rotations, with four OpenMP threads. Each process starts fresh. Timings include loading, validation, filtering, correlation and writing results. External comparisons and fixture construction are excluded.

| Workload | Min Liu SAC | Previous SAC | Native SAC | Previous MiniSEED | Native MiniSEED | Native mixed |
|---|---:|---:|---:|---:|---:|---:|
| Original event cuts, 1 pair | 0.091 | 0.182 | 0.072 | 0.180 | 0.170 | 0.170 |
| Daily excerpt, 1 pair | 0.091 | 0.178 | 0.072 | 0.180 | 0.170 | 0.170 |
| Full day, 1 pair | 0.091 | 0.221 | 0.102 | 0.612 | 0.232 | 0.217 |
| 120 individual cuts, 1,200 pairs | 0.117 | 0.411 | 0.154 | 0.405 | 0.279 | 0.296 |
| Distributed full day, 600 pairs | 0.193 | 0.815 | 0.193 | 1.401 | 0.325 | 0.319 |
| Distributed full day, 30,000 pairs | 0.553 | 1.541 | 0.367 | 2.118 | 0.498 | 0.489 |

The original accepted four rows per pair with the demo settings. Both FDTCC2 revisions accepted five. FDTCC2 uses separate SNR and correlation filters and more precise daily timing. The controls below use an SNR threshold of −1 to reduce differences due to SNR rejection. The standard settings above remain appropriate for reproducing the demo.

### Controls with byte-identical `dt.cc` output

| Workload | Accepted rows | Min Liu SAC | Native SAC | Native MiniSEED |
|---|---:|---:|---:|---:|
| Original event cuts, 1 pair | 5 | 0.093 s | 0.075 s | 0.174 s |
| 120 individual cuts, 1,200 pairs | 6,000 | 0.119 s | 0.154 s | 0.284 s |
| Two fixed times, 30,000 pairs | 150,000 | 0.573 s | 0.367 s | 0.490 s |

The fixed-time case reuses two waveform locations and benefits from caching. In the distributed full-day case, the original’s printed differential times varied by up to 0.02 seconds relative to FDTCC2. Native FDTCC2 matched the prior FDTCC2 results, the corresponding synthetic event cuts and the input-order checks. The comparisons in [agreement.csv](agreement.csv) join rows on event IDs, station and phase.

## Memory, disk use and thread scaling

Median peak RSS in MiB in three separate memory runs on the 30,000-pair distributed workload. Worker and launcher peaks may occur at different times.

| Program | Worker or executable | Python launcher |
|---|---:|---:|
| Min Liu original | 235.30 | — |
| Previous FDTCC2 SAC | 70.70 | 13.52 |
| Native FDTCC2 SAC | 41.17 | 13.52 |
| Previous FDTCC2 MiniSEED | 80.36 | 13.42 |
| Native FDTCC2 MiniSEED | 85.83 | 13.48 |

With default settings, worker peak RSS fell 29.53 MiB for SAC and rose 5.47 MiB for MiniSEED. Setting `FDTCC_WINDOW_MIB=4` reduced observed worker peaks to 28.47 MiB for SAC and 70.25 MiB for MiniSEED in the timing runs. The job used seven batches. This variable targets arrival windows only. The record cache stays bounded at 8 MiB of decoded samples or 2,048 records.

| Native configuration | SAC | MiniSEED |
|---|---:|---:|
| 1 thread | 0.990 s | 1.126 s |
| 4 threads | 0.367 s | 0.498 s |
| 8 threads | 0.263 s | 0.391 s |
| 4 threads, 4 MiB window target | 0.388 s | 0.518 s |
| 4 threads, compact JSON | 0.349 s | 0.478 s |
| 4 threads, 49 stations listed, 3 with data | 0.418 s | 0.543 s |
| 4 threads, equivalent integer counts, STEIM2, relaxed SNR | 0.363 s | 0.474 s |

All 2,250 waveform checksums matched after the runs. Every FDTCC2 execution left only `dt.cc` and `dt.cc.json` in its output directory. No converted waveforms, on-disk index or persistent cache were created. For 150,000 accepted measurements the detailed JSON used about 17 MB. With `FDTCC_MEASUREMENTS=0`, it used 1,744 bytes for SAC and 1,787 bytes for MiniSEED while preserving the same `dt.cc`.

## Verification and scope

The benchmark comprised 228 timings and 15 memory runs across 20 scenarios. It checked repeated output hashes, component choices, per-event SNRs and rejection counts. The 426 regression checks include 110 release tests and 158 component cases in each format. The native-read test alone checks 185 windows and three deliberate truncations. AddressSanitizer and UndefinedBehaviorSanitizer runs used the same tests with leak detection disabled.

All three builds used Apple Clang `-O2`, the same OpenMP and SAC DSP libraries, and normal filesystem caching. The demo uses three active stations. The synthetic day repeats two 100 Hz patterns from those recordings across 1,200 event IDs at 72-second intervals, with zero padding between events. Default MiniSEED files use FLOAT32 and 4,096-byte records. The separate compressed test uses STEIM2 counts verified against integer-valued SAC. Larger field archives, Linux and network storage remain untested here.

See the [release checks](../RELEASE_CHECKS.txt) for the test configuration and the [installation guide](../INSTALL.md) for the regression commands.
