# DNPSOUP

[![CircleCI](https://circleci.com/gh/cyang019/dnpsoup.svg?style=svg)](https://circleci.com/gh/cyang019/dnpsoup)

> **D**ynamic **N**uclear **P**olarization **S**imulation **O**ptimized with a **U**nified **P**ropagator

DNPSOUP simulates dynamic nuclear polarization (DNP) without your having to derive a
single equation. You describe the spin system, the microwave and RF pulse sequence and
the experimental settings, and DNPSOUP computes the nuclear polarization enhancement
from one or more electrons: for example a field profile, a buildup curve or a
scan of a pulse parameter, with or without magic angle spinning (MAS).

DOI: [10.1016/j.jmr.2021.107107](https://doi.org/10.1016/j.jmr.2021.107107) ·
Questions and suggestions: `yangcnju@gmail.com`

## Which one do I need?

DNPSOUP is three projects. The GUI and the Python SDK both include the simulation
engine, so neither needs a separate install.

| If you want to… | Use |
|---|---|
| Build inputs with a form, run them and plot the result | [**dnpsoup-gui**](https://github.com/cyang019/dnpsoup-gui): desktop app for macOS and Windows ([download](https://github.com/cyang019/dnpsoup-gui/releases/latest)) |
| Script inputs, run sweeps and analyze results in Python or Jupyter | [**dnpsoup-python**](https://github.com/cyang019/dnpsoup-python): `pip install dnpsoup` |
| Run the engine from the command line, on a cluster, or build it yourself | **this repository**: the C++ engine `dnpsoup_exec` |

All three read and write the same JSON input files, described by the JSON Schema
maintained in [dnpsoup-python](https://github.com/cyang019/dnpsoup-python/tree/main/schema).

--------
## Table of Contents
- [Background](#background)
- [Install the engine](#install-the-engine)
  - [Prebuilt binaries](#prebuilt-binaries)
  - [Build on Linux or macOS](#build-on-linux-or-macos)
  - [Build on Windows](#build-on-windows)
- [Run a simulation](#run-a-simulation)
- [Input files](#input-files)
- [Examples](#examples)
- [Authors](#authors)
- [Citing DNPSOUP](#citing-dnpsoup)
- [Acknowledgements](#acknowledgements)
- [Funding](#funding)
- [Links](#links)
- [License](#license)
- [Releasing (maintainers)](#releasing-maintainers)

----
## Background

### Nuclear Magnetic Resonance (NMR)

NMR is an analytical technique that uses a high-field magnet to probe molecular structure
and dynamics through the nuclear spins.
  - [What is NMR (http://chem.ch.huji.ac.il/nmr/whatisnmr/whatisnmr.html)](http://chem.ch.huji.ac.il/nmr/whatisnmr/whatisnmr.html)
  - [Solid-state NMR spectroscopy (https://www.nature.com/articles/s43586-020-00002-1)](https://www.nature.com/articles/s43586-020-00002-1)
  - [Keeler notes (http://www-keeler.ch.cam.ac.uk/lectures/)](http://www-keeler.ch.cam.ac.uk/lectures/)

### Dynamic Nuclear Polarization (DNP)

DNP transfers the much larger electron polarization, typically from an exogenous organic
radical, to nearby nuclei, giving large gains in NMR sensitivity.

  - [High-field DNP (https://griffingroup.mit.edu/high-field-dnp)](https://griffingroup.mit.edu/high-field-dnp#overlay-context=research/nmr-methodology)

## Install the engine

### Prebuilt binaries

Each [release](https://github.com/cyang019/dnpsoup/releases) has a folder per platform
and a `SHA256SUMS` file:

| Platform | Download |
|---|---|
| macOS 12+ on Apple silicon | `dnpsoup-<version>-macos-arm64.tar.gz` |
| macOS 12+ on Intel | `dnpsoup-<version>-macos-x86_64.tar.gz` |
| Linux x86_64 (glibc 2.28+, e.g. Ubuntu 20.04, RHEL 8) | `dnpsoup-<version>-linux-x86_64.tar.gz` |
| 64-bit Windows 10+ | `dnpsoup-<version>-windows-x86_64.zip` |

Extract it and run `dnpsoup_exec` (`dnpsoup_exec.exe` on Windows) from that folder.
Keep the libraries next to it: the folder already has everything the engine needs,
including OpenBLAS on Linux and Windows and the Visual C++ runtime on Windows.

```bash
./dnpsoup_exec --version      # prints the engine and input schema versions
```

The macOS binaries are signed and notarized by Apple, so they run even when downloaded
in a browser; the first run needs an internet connection for macOS to check them.
`THIRD-PARTY-LICENSES.txt` (Linux) and `LICENSE-OpenBLAS.txt` (Windows) cover the
bundled libraries.

### Build on Linux or macOS

You need a C++17 compiler, CMake 3.14 or newer, Ninja and git.

**Ubuntu**

``` bash
sudo apt-get update
sudo apt-get install -y g++ git cmake ninja-build libopenblas-dev liblapacke-dev libpthread-stubs0-dev gfortran libatlas-base-dev
```

**Manjaro**

```bash
sudo pacman -Syu clang cmake ninja git openblas lapacke
```

**macOS**: install the Xcode Command Line Tools (`xcode-select --install`) and
[Homebrew](https://brew.sh), then `brew install cmake ninja`. The build uses Apple's
Accelerate framework for linear algebra.

Then build and run the tests:

```bash
git clone --recursive https://github.com/cyang019/dnpsoup.git
cd dnpsoup
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/tests/test_dnpsoup_core
```

The engine is `build/dnpsoup_cli/dnpsoup_exec`. `--recursive` fetches the `matrix`
submodule; in an existing clone, run `git submodule update --init`.

### Build on Windows

You need [Visual Studio](https://visualstudio.microsoft.com) or its Build Tools with
*Desktop development with C++* (it includes CMake and Ninja), [git](https://git-scm.com/download/win)
and OpenBLAS: download `OpenBLAS-<version>-x64.zip` from
[OpenBLAS releases](https://github.com/OpenMathLib/OpenBLAS/releases) and extract it,
for example to `C:\OpenBLAS`. Then, in the *x64 Native Tools Command Prompt for VS*:

```bat
git clone --recursive https://github.com/cyang019/dnpsoup.git
cd dnpsoup
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=OFF ^
  -DBLAS_LIBRARIES=C:/OpenBLAS/lib/libopenblas.lib -DCBLAS_INCLUDE_DIRS=C:/OpenBLAS/include ^
  -DDNPSOUP_BUNDLE=ON -DDNPSOUP_BUNDLE_DLL_DIRS=C:/OpenBLAS/bin
cmake --build build --target dnpsoup_exec
cmake --install build --prefix dnpsoup-windows
```

`dnpsoup-windows` then holds a folder like the release zip (`DNPSOUP_BUNDLE` needs
CMake 3.21 or newer). To run `build\out\dnpsoup_exec.exe` directly instead, put
`C:\OpenBLAS\bin` on `PATH`. Without `BLAS_LIBRARIES`, the build looks for Intel oneMKL
in its default location. The release workflow (`.github/workflows/release.yml`) builds
the same way.

## Run a simulation

```bash
dnpsoup_exec input.json output.result
```

The output file starts with a `#` line naming the task, followed by the result: one
number for an Intensity task, or one line per point for a field profile, buildup or scan. `dnpsoup_exec` exits with a non-zero status
and an error message if the input is invalid, and then leaves the output file alone.

### Expect long run times

Most simulations take a while, especially field profiles with powder averaging: every
field point is simulated for every powder orientation, twice (with and without
microwaves) to compute the enhancement. Larger spin systems, more powder orientations
and smaller MAS increments all add to the run time.

- Start with a coarse sweep and a small `zcw` powder set, then refine.
- Set `"ncores"` in `settings` to use more cores, and set `OMP_NUM_THREADS=1` (for
  example in your `.bashrc`) so the linear algebra library doesn't start threads of its own.
- Progress (percentage, elapsed time, estimated time left) prints every 10 s; change
  the interval with `DNPSOUP_PROGRESS_INTERVAL=<seconds>`, or set it to 0 to turn it off.
  Field profiles write each finished point to the output file, so a stopped run keeps
  the points it finished.

## Input files

An input file has three parts: `spinsys` (the spins, their positions and relaxation
times, and their interactions), `pulseseq` (the microwave and RF pulse sequence) and
`settings` (the task to run and the magnet, microwave source and probe). This complete
input computes the enhancement of one proton 6.6 Å from an electron under 1 MHz
continuous microwave irradiation, without MAS:

```json
{
  "spinsys": {
    "euler": {"alpha": 0, "beta": 0, "gamma": 0},
    "spins": {
      "1": {"type": "e", "x": 0, "y": 0, "z": 0, "t1": 0.001, "t2": 0.000001},
      "2": {"type": "H", "x": 3, "y": 3, "z": 5, "t1": 1, "t2": 0.001}
    },
    "interactions": [
      {"name": "shielding", "entries": {"id": 1, "x": 2.00252, "y": 2.00252, "z": 2.00252,
        "euler": {"alpha": 0, "beta": 0, "gamma": 0}}},
      {"name": "hyperfine", "entries": {"id1": 1, "id2": 2}}
    ],
    "irradiation": ["e"]
  },
  "pulseseq": {
    "increment": 1e-9,
    "components": {"mw": {"e": {"frequency": 1e6, "phase": 0, "offset": null}}},
    "sections": {"drive": {"type": "Pulse", "size": 8, "names": ["mw"]}},
    "sequence": ["drive"]
  },
  "settings": {
    "task": "Intensity",
    "acq": "H",
    "Magnet": {"b0": 9.34},
    "Gyrotron": {"em_frequency": 263e9},
    "Probe": {"mas_frequency": 0, "temperature": 100}
  }
}
```

Units are SI: positions in Å, times in s, frequencies in Hz, fields in T. The other
tasks (`FieldProfile`, `BuildUp`, `PowderBuildUp`, `scan1d`, …) add their own settings;
the [examples](#examples) cover each kind. The full format, with every allowed key, is
the JSON Schema in [`schema/`](./schema), maintained in
[dnpsoup-python](https://github.com/cyang019/dnpsoup-python/tree/main/schema). The GUI
and the Python SDK check an input against it before running it.

## Examples

Each example has its inputs, the results and a Jupyter notebook that plots them.

+ [Solid Effect and Overhauser Effect](./examples/01_solid_effect_and_overhauser_effect/se_oe_visualization.ipynb)

+ [Cross Effect](./examples/02_cross_effect/ce_visualization.ipynb)

+ [NOVEL](./examples/03_novel/NOVEL_visualization.ipynb)

+ [Off-resonance NOVEL](./examples/04_off_resonance_novel/OffresNOVEL_visualization.ipynb)

+ [ISE and SSE](./examples/05_ise_sse/ISE_SSE_visualization.ipynb)

+ [TOP-DNP](./examples/06_top_dnp/top_dnp_visualization.ipynb)

## Authors
Chen Yang, Kong Ooi Tan, and Robert G. Griffin

## Citing DNPSOUP
Yang, C., Tan, K. O., & Griffin, R. G. (2021). DNPSOUP: A simulation software package for dynamic nuclear polarization. Journal of Magnetic Resonance, 107107.
DOI: [10.1016/j.jmr.2021.107107](https://doi.org/10.1016/j.jmr.2021.107107)


## Acknowledgements

- The authors would like to thank Prof. Sheetal Kumar Jain for initial discussions and encouragement on creating a separate simulation package.
- The authors would also like to thank Dr. Kan-Nian Hu for discussions on cross effect, and Dr. John Wright for computational resources of PSFC at MIT. 
- Chen Yang thanks Professor Leonard Mueller for introducing him to solid-state NMR and product operators. 
- Chen Yang also thanks his family for support, and Mr. Xiang Gao for his suggestions on debugging frontend javascript code.

## Funding

+ High Field DNP and EPR in Biological Systems:
  [https://grantome.com/grant/NIH/R01-GM132997-32](https://grantome.com/grant/NIH/R01-GM132997-32)

+ MIT/Harvard Center for Magnetic Resonance:
  [https://grantome.com/grant/NIH/P41-GM132079-01](https://grantome.com/grant/NIH/P41-GM132079-01)

+ Advancing NMR Sensitivity Beyond Continuous-Wave DNP - PulsedDNP: [https://anr.fr/Project-ANR-20-ERC9-0008](https://anr.fr/Project-ANR-20-ERC9-0008)


## Links

+ Griffin Group website: [https://griffingroup.mit.edu](https://griffingroup.mit.edu)
+ Kong Ooi Tan's Webpage: [https://www.chimie.ens.fr/tan](https://www.chimie.ens.fr/tan)


## License

[BSD-3-Clause License](./LICENSE)


## Releasing (maintainers)

1. Set `project(VERSION)` in `CMakeLists.txt`, merge to `main`, then tag:

   ```bash
   git fetch origin
   git tag -a v<version> -m "dnpsoup <version>" origin/main
   git push origin v<version>
   ```

2. The `release` workflow builds the four bundles. It then signs and notarizes the
   macOS bundles in the `release` environment, which only `v*` tags can use; approve
   it when the run asks. Then it tests every bundle on its platform and publishes them
   with `SHA256SUMS` as a GitHub Release.

Signing uses the `release` environment's secrets `MACOS_CERTIFICATE_P12` (base64),
`MACOS_CERTIFICATE_PASSWORD`, `APPLE_API_KEY_P8`, `APPLE_API_KEY_ID` and
`APPLE_API_ISSUER_ID`. Notarization waits up to 2 hours per bundle; if Apple has not
answered by then, the job fails with the submission id, and **Re-run failed jobs**
submits again.

After a release, update the pinned engine in
[dnpsoup-python](https://github.com/cyang019/dnpsoup-python#releasing) and
[dnpsoup-gui](https://github.com/cyang019/dnpsoup-gui#release).
