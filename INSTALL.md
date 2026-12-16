# Installing FDTCC2

The [release checks](RELEASE_CHECKS.txt) used macOS 14.3 on Apple Silicon, Apple Clang 15, Homebrew OpenMP and Python 3.12.11. The same build reads binary SAC, MiniSEED 2 and mixed input.

## 1. Check the prerequisites

- Install Git, Make and a C compiler with OpenMP support. On macOS, use the Xcode Command Line Tools (`xcode-select --install` if needed). With Homebrew, run `brew install python@3.12 libomp` to install Python and the OpenMP runtime.
- Install the SAC distribution with `libsac` and `libsacio` for your CPU architecture. The filter code links against these libraries even for MiniSEED input. The default location is `/usr/local/sac/lib`. For another location, set `export SAC_PREFIX=/path/to/sac` to the directory containing `lib` before building.

## 2. Clone and install the Python packages

Use Git to preserve the demo's symbolic links. Run the remaining commands from the repository root.

```sh
git clone https://github.com/Dal-mzhang/FDTCC2.git
cd FDTCC2
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip check
```

If `python3.12` is missing from your PATH on Apple Silicon, use `/opt/homebrew/opt/python@3.12/bin/python3.12 -m venv .venv` after the Homebrew installation. Reactivate the environment with `source .venv/bin/activate` in each new shell.

## 3. Build the native library

On macOS with Apple Clang, the Makefile detects the standard Homebrew OpenMP location and builds `bin/libfdtcc.dylib`.

```sh
make -C src
```

For a custom Homebrew location or an `omp.h` or `-lomp` error, check that `libomp` is installed and rebuild with `make -B -C src CC=clang OMP_PREFIX="$(brew --prefix libomp)"`. For `-lsac` or `-lsacio` errors, check the libraries under `${SAC_PREFIX:-/usr/local/sac}/lib` and rebuild after correcting the path.

On Linux, use `make -C src CC=gcc` with OpenMP and SAC libraries suitable for linking into a shared object. The target is `bin/libfdtcc.so`. This release has yet to be tested on Linux.

## 4. Verify daily and event input

```sh
python Demo/runFDTCC.py --mode 0 --threads 4 --output-dir demo-output/daily
cmp Demo/dt.cc demo-output/daily/dt.cc
python Demo/runFDTCC.py --mode 1 --threads 4 --output-dir demo-output/event
cmp Demo/dt.cc demo-output/event/dt.cc
```

Both comparisons should finish silently. Each directory should contain `dt.cc` with five measurements for pair 1–7 and a diagnostic report, `dt.cc.json`. Both modes share the bundled MiniSEED recordings. If only event mode fails, check that `Demo/waveforms/1` and `Demo/waveforms/7` link to `20190704`.

To check both waveform formats, run all three suites. They generate temporary test data from the bundled examples.

```sh
python tests/test_release.py --report test-results.json
python tests/s_components.py --format sac
python tests/s_components.py --format mseed
```

The expected counts are 110 release checks and 158 component checks per format, 426 in total.

## Updating an existing clone

From a clean checkout of `main` with your virtual environment activated, run

```sh
git pull --ff-only
python -m pip install -r requirements.txt
python -m pip check
make -B -C src
```

Repeat the demo checks after rebuilding. If Python reports `No module named 'pkg_resources'`, run the requirements installation again in the active environment. ObsPy 1.4.2 imports that module at startup, so [requirements.txt](requirements.txt) includes `setuptools<81` alongside ObsPy and NumPy.

See the [README](README.md) for waveform layout and memory settings and the [benchmarks](benchmarks/README.md) for timings, memory measurements and reproduction steps.
