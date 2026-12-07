# DNPSOUP

[![CircleCI](https://circleci.com/gh/cyang019/dnpsoup.svg?style=svg)](https://circleci.com/gh/cyang019/dnpsoup)


> **D**ynamic **N**uclear **P**olarization **S**imulation **O**ptimized with a **U**nified **P**ropagator

DNPSOUP let users simulate field profiles **without preparing a single equation**. It gives insights about polarization enhancement on nuclei(s) due to the presence of electron(s) and EM radiations, with or without Magic Angle Spinning (MAS).

DOI: [10.1016/j.jmr.2021.107107](https://doi.org/10.1016/j.jmr.2021.107107)

please email `yangcnju@gmail` for questions or suggestions.

## Companion Projects

**dnpsoup-gui** is a graphical user interface that helps generating simulation inputs:

[https://github.com/cyang019/dnpsoup-gui](https://github.com/cyang019/dnpsoup-gui)

**dnpsoup-python** is a Python SDK for building and validating simulation inputs, running `dnpsoup_exec` and reading its results. It also maintains the JSON Schema for input files that the engine, the GUI and the SDK share:

[https://github.com/cyang019/dnpsoup-python](https://github.com/cyang019/dnpsoup-python)

--------
## Table of Contents
- [Background Knowledge](#background-knowledge)
- [Getting Started (Linux / MacOS)](#getting-started-for-linux-and-macos)
- [Expect Long Run Times](#expect-long-run-times)
- [Getting Started (Windows)](#getting-started-for-windows)
- [Expected Input JSON File Format](#expected-input-json-file-format)
- [Authors](#authors)
- [Citing DNPSOUP](#citing-dnpsoup)
- [Acknowledgements](#acknowledgements)
- [External Links](#links)
- [License](#license)


----
## Background Knowledge

### Nuclear Magnetic Resonance (NMR)

NMR is an analytical chemistry technique that utilizes a high field magnet to measure molecular or atomic structures.
  - [What is NMR (http://chem.ch.huji.ac.il/nmr/whatisnmr/whatisnmr.html)](http://chem.ch.huji.ac.il/nmr/whatisnmr/whatisnmr.html)
  - [Solid-state NMR spectroscopy (https://www.nature.com/articles/s43586-020-00002-1)](https://www.nature.com/articles/s43586-020-00002-1)
  - [Keeler notes (http://www-keeler.ch.cam.ac.uk/lectures/)](http://www-keeler.ch.cam.ac.uk/lectures/)


### Dynamic Nuclear Polarization (DNP)

DNP relies on the transfer of electron polarization (typically from an organic based exogenous radical) to neighboring nuclei offering significant gains in sensitivity.

  - [High-field DNP (https://griffingroup.mit.edu/high-field-dnp)](https://griffingroup.mit.edu/high-field-dnp#overlay-context=research/nmr-methodology)


## Getting Started for Linux and MacOS

### Prebuilt Binaries

Each [release](https://github.com/cyang019/dnpsoup/releases) has a `dnpsoup-<version>-<platform>.tar.gz` for macOS (arm64, x86_64) and Linux x86_64 (glibc 2.28 or newer), a `dnpsoup-<version>-windows-x86_64.zip` from 0.2.2 on (see [Windows](#getting-started-for-windows)), plus `SHA256SUMS`. Extract it and run `dnpsoup_exec` from that folder; keep the libraries next to it. `dnpsoup_exec --version` prints the engine and input schema versions. From 0.2.2 on, the macOS bundles are signed with a Developer ID and notarized by Apple, so they also run when downloaded in a browser; the first run needs an internet connection for macOS to check the notarization. `THIRD-PARTY-LICENSES.txt` (Linux) and `LICENSE-OpenBLAS.txt` (Windows) cover the libraries a bundle carries.

To publish a release, set `project(VERSION)` in `CMakeLists.txt` and push a matching tag `v<version>`. The `release` workflow builds, signs and notarizes (macOS), tests and uploads the bundles. Notarization waits up to 2 hours per bundle; if Apple has not answered by then, the job fails with the submission id, and **Re-run failed jobs** submits again. Signing uses the secrets `MACOS_CERTIFICATE_P12`, `MACOS_CERTIFICATE_PASSWORD`, `APPLE_API_KEY_P8`, `APPLE_API_KEY_ID` and `APPLE_API_ISSUER_ID` of the repository's `release` environment, which only `v*` tags can use.

### Download

``` bash
git clone --recursive https://github.com/cyang019/dnpsoup.git
```

### Prerequisites

- c++ compiler that supports c++17 features
- cmake version 3.14.7 and above

### Install Dependencies

#### Ubuntu

``` bash
sudo apt-get update
sudo apt-get install -y g++ git cmake ninja-build libopenblas-dev liblapacke-dev libpthread-stubs0-dev gfortran libatlas-base-dev
```

#### Manjaro Linux

```bash
sudo pacman -Syu clang cmake ninja git openblas lapacke
```

#### MacOS

Install xcode and homebrew

```bash
# homebrew
brew install cmake ninja git
```

### Build

```bash
# can put this line in .bashrc
export OMP_NUM_THREADS=1

# in the root directory of dnpsoup
mkdir build
cd build
cmake .. -GNinja -DCMAKE_BUILD_TYPE=Release
ninja

# test if build was succesful
./tests/test_dnpsoup_core
```

### Usage

To execute dnpsoup:
``` bash
# in the root directory of dnpsoup
./build/dnpsoup_cli/dnpsoup_exec [input json file path] [output file path]
```

### Expect Long Run Times

Most simulations are long running, especially field profiles with powder averaging: every sweep point is simulated for every powder angle (twice, to compute the enhancement). Larger spin systems, more powder angles and smaller MAS increments all add to the run time.

- Test with a coarse sweep and a small `zcw` set first, then refine.
- Set `"ncores"` in `settings` to use more cores, and keep `OMP_NUM_THREADS=1`.
- Progress (percentage, elapsed time, ETA) prints every 10 s; change it with `DNPSOUP_PROGRESS_INTERVAL=<seconds>` (0 turns it off). Field profiles write each finished point to the output file, so a stopped run keeps its results.

## Getting Started for Windows

### Prebuilt Binaries

From 0.2.2 on, each [release](https://github.com/cyang019/dnpsoup/releases) has `dnpsoup-<version>-windows-x86_64.zip` for 64-bit Windows 10 or newer. Extract it and run `dnpsoup_exec.exe` from that folder, for example in PowerShell:

```powershell
.\dnpsoup_exec.exe --version
.\dnpsoup_exec.exe input.json output.result
```

The folder also holds `dnpsoup_core.dll`, `matrix.dll`, OpenBLAS (`libopenblas.dll`) and the Visual C++ runtime, so nothing else needs installing; keep them next to `dnpsoup_exec.exe`.

### Build from Source

The release workflow (`.github/workflows/release.yml`) builds the same way.

1. Install [Visual Studio](https://visualstudio.microsoft.com) (or its Build Tools) with *Desktop development with C++*, which includes CMake and Ninja, and [git](https://git-scm.com/download/win).
2. Download `OpenBLAS-<version>-x64.zip` from [OpenBLAS releases](https://github.com/OpenMathLib/OpenBLAS/releases) and extract it, e.g. to `C:\OpenBLAS`.
3. In the *x64 Native Tools Command Prompt for VS*:

```bat
git clone --recursive https://github.com/cyang019/dnpsoup.git
cd dnpsoup
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=OFF ^
  -DBLAS_LIBRARIES=C:/OpenBLAS/lib/libopenblas.lib -DCBLAS_INCLUDE_DIRS=C:/OpenBLAS/include ^
  -DDNPSOUP_BUNDLE=ON -DDNPSOUP_BUNDLE_DLL_DIRS=C:/OpenBLAS/bin
cmake --build build --target dnpsoup_exec
cmake --install build --prefix dnpsoup-windows
```

`dnpsoup-windows` then holds a folder like the release zip. To run `build\out\dnpsoup_exec.exe` directly, put `C:\OpenBLAS\bin` on `PATH`. Without `BLAS_LIBRARIES`, the build looks for Intel oneMKL in its default location instead.

## Examples

+ [Solid Effect and Overhauser Effect](./examples/01_solid_effect_and_overhauser_effect)

+ [Cross Effect](./examples/02_cross_effect/ce_visualization.ipynb)

+ [NOVEL](./examples/03_novel/NOVEL_visualization.ipynb)

+ [Offres-NOVEL](./examples/04_off_resonance_novel/OffresNOVEL_visualization.ipynb)

+ [ISE SSE](./examples/05_ise_sse/ISE_SSE_visualization.ipynb)

+ [TOP-DNP](./examples/06_top_dnp/top_dnp_visualization.ipynb)


## Input JSON File Example

```json
{
  "spinsys": {
    "euler": {
      "alpha": 0.0,
      "beta": 0.0,
      "gamma": 0.0
    },
    "interactions": [
      {
        "entries": {
        },
        "name": "csa/shielding/hyperfine/dipole/scalar"
      }
    ],
    "spins": {
      "spin-id": {
        "type": "e/H1/C13 etc",
        "x": 0.0,
        "y": 0.0,
        "z": 0.0,
        "t1": 1.0e-3,
        "t2": 1.0e-6
      }
    }
  },
  "pulseseq": {
    "name": "name of the pulse sequence",
    "components": {
      "emr-name": {
        "channel-name": {
          "frequency": 1.0e6,
          "offset": 0.0,
          "phase": 0.0
        }
      }
    },
    "increment": 1.0e-9,
    "sections": {
      "section-name": {
        "names": [
          "name1"          
        ],
        "params": {},
        "size": 100,
        "type": "section-type"
      }
    },
    "sequence": [
      "section1", "section2", "section3"
    ]
  },
  "settings": {
    "euler": {
      "alpha": 0.0,
      "beta": 0.0,
      "gamma": 0.0
    },
    "ncores": 1,
    "acq": "H1",
    "Magnet": {
      "b0": 9.4
    },
    "Gyrotron": {
      "em_frequency": 263.0e9
    },
    "Probe": {
      "mas_frequency": 0.0,
      "temperature": 77.0,
      "mas_increment": 1e-5
    },
    "task": "FieldProfile",

    "other-task-related-entries"
  }
}
```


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

## Fundings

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

