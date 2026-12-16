# Reproducing the FDTCC2 benchmarks

Start at the root of a full Git clone of [FDTCC2](https://github.com/Dal-mzhang/FDTCC2) with the [macOS build prerequisites](../../INSTALL.md) installed. This example uses Apple Silicon, Python 3.12, Apple Clang, Homebrew libomp and the SAC libraries in `/usr/local/sac/lib`. The memory hook assumes macOS RSS units.

The benchmark scripts create about **1.1 GiB of test waveforms** in a disposable directory. Normal FDTCC2 runs read your existing recordings directly. The verifier compares the test input checksums before and after the benchmarks.

## Prepare the three builds

Use a full clone so both historical FDTCC2 revisions are available to `git archive`. Keep the same terminal open for the following steps.

```sh
repo="$(git rev-parse --show-toplevel)"
work="$(mktemp -d)"
cp -R "$repo/benchmarks/reproduce/." "$work/"
cd "$work"
git clone https://github.com/MinLiu19/FDTCC.git minliu
git -C minliu checkout --detach 86b49929fadf82f9fd6a1c7b9b584d4a9da7697a
mkdir -p before dist/FDTCC2
git -C "$repo" archive 70df2ed09e790761d9b820aa5bf5c42a9c553ee8 | tar -x -C before
git -C "$repo" archive 40e961eb063b4f5650051399eb0f00bb69926899 | tar -x -C dist/FDTCC2

python3.12 -m venv venv
venv/bin/python -m pip install -r dist/FDTCC2/requirements.txt
venv/bin/python -m pip check
cc -O2 -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include \
  minliu/src/FDTCC.c minliu/src/sacio.c -o original \
  -L/opt/homebrew/opt/libomp/lib -lomp -L/usr/local/sac/lib -lsac -lsacio -lm
make -B -C before/src CFLAGS=-O2
make -B -C dist/FDTCC2/src CFLAGS=-O2
venv/bin/python inputs.py minliu
venv/bin/python extra.py
```

When building the original C program, the compiler may report conversion-format warnings from its legacy pair parser. The synthetic comparisons supply pair headers and a separate phase file. Run the two fixture creation scripts once, outside the timing loop.

## Benchmarks

```sh
venv/bin/python timings.py pilot
venv/bin/python timings.py suite
venv/bin/python verify.py
venv/bin/python analyze.py --save
```

Inspect the results in `$work`. Compare the generated `agreement.csv` with [the published agreement table](../agreement.csv). Timings and peak memory will vary across machines. You can discard the temporary working directory when finished.

The pilot runs once per version and format on the dense full day. `quick` runs just the three accelerated formats. The pilot and quick results are excluded from the final statistics. The suite runs the `main`, `matched`, `scale`, `compressed` and `memory` groups in sequence. Rerun one group by giving its name in place of `suite`. Each group replaces its own JSONL file. Each scenario has three rotations by default. The command `timings.py suite --repeat 1` is suitable for a single smoke test. Avoid other CPU-intensive tasks when collecting medians.

- `MinLiu` is the original SAC program. `BeforeSAC` and `BeforeMiniSEED` use the earlier dual-format build (`70df2ed`). `SAC`, `MiniSEED` and `Mixed` use the accelerated build (`40e961e`).
- Timing starts before process launch and stops on return. External checks, sample creation and result comparison are excluded. Tests use independent working directories and normal filesystem caching.
- The original demos use 49 listed stations with three active stations. Synthetic workloads use those three stations and nine components, with an additional 49-station sparse-coverage test. The 120-event case uses individual event folders. The full day duplicates two waveform patterns at 72-second intervals over 1,200 events, with 600 or 30,000 pairs. The fixed-clock control reuses two waveform times. A separate dataset uses integer counts and STEIM2. Do not infer field accuracy or real archive throughput from these synthetic repetitions.
- Production settings use SNR threshold 1. Relaxed comparisons (`equal-*`, `fixed-*`, `no-filter` and `steim2`) use −1 to reduce differences from SNR rejection. Only compare exactly matched outputs where the corresponding SHA-256 digests agree.
- Peak worker RSS for the two FDTCC2 releases comes from their reports. A separate measurement group loads the Python exit hook in `meter` to record process peaks individually for the worker and launcher. Min Liu's peak RSS comes from `wait4`. Keep `meter` off the default `PYTHONPATH`.
- `trials.csv` contains individual executions, `summary.csv` aggregates each scenario and implementation, and `agreement.csv` compares printed differential times and CC values by pair, station and phase. `comparison.csv` shows timing ratios against previous and original builds. `verify.py` checks input hashes, repeatability, identical `dt.cc` and diagnostic data for equivalent formats, and controlled agreement with the original.
