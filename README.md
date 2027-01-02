<!--
  Copyright (C) 2017-2027 Theodore Chang

  This program is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with this program.  If not, see <http://www.gnu.org/licenses/>.
-->

<div align="center">

<img src="Resource/suanPan-animated.svg" width="200" alt="suanPan logo"/>

# suanPan

**An Open Source, Parallel and Heterogeneous Finite Element Analysis Framework**

<p>
<a href="https://tlcfem.github.io/suanPan-manual/latest/SUMMARY/">📖 Documentation</a> ·
<a href="Example/">🧪 Examples</a> ·
<a href="https://github.com/TLCFEM/suanPan/releases">📦 Releases</a> ·
<a href="https://github.com/TLCFEM/suanPan/issues/new?template=FEATURE_REQUEST.yml">💡 Request a Feature</a> ·
<a href="https://github.com/TLCFEM/suanPan/issues/new?template=BUG_REPORT.yml">🐛 Report a Bug</a>
</p>

<p>
<a href="https://suanpan-manual.readthedocs.io/?badge=latest"><img src="https://readthedocs.org/projects/suanpan-manual/badge/?version=latest" alt="Documentation"/></a>
<a href="https://doi.org/10.5281/zenodo.1285221"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.1285221.svg" alt="DOI"/></a>
<a href="https://codecov.io/gh/TLCFEM/suanPan"><img src="https://codecov.io/gh/TLCFEM/suanPan/branch/dev/graph/badge.svg?token=65BF9DF697" alt="Coverage"/></a>
<a href="https://coveralls.io/github/TLCFEM/suanPan?branch=dev"><img src="https://coveralls.io/repos/github/TLCFEM/suanPan/badge.svg?branch=dev" alt="Coveralls"/></a>
<a href="https://app.codacy.com/gh/TLCFEM/suanPan/dashboard"><img src="https://app.codacy.com/project/badge/Grade/1ea08c43edf342a8b00b21e585e63503" alt="Codacy"/></a>
<a href="https://www.codefactor.io/repository/github/tlcfem/suanpan"><img src="https://www.codefactor.io/repository/github/tlcfem/suanpan/badge" alt="CodeFactor"/></a>
</br>
<a href="https://github.com/TLCFEM/suanPan/releases"><img src="https://img.shields.io/github/release-pre/TLCFEM/suanPan.svg?color=44cc11" alt="Release"/></a>
<a href="https://github.com/TLCFEM/suanPan/actions/workflows/build-develop.yml"><img src="https://github.com/TLCFEM/suanPan/actions/workflows/build-develop.yml/badge.svg?branch=dev" alt="CI/CD"/></a>
<a href="https://copr.fedorainfracloud.org/coprs/tlcfem/suanPan/"><img src="https://copr.fedorainfracloud.org/coprs/tlcfem/suanPan/package/suanPan/status_image/last_build.png" alt="Copr build"/></a>
<a href="https://github.com/TLCFEM/suanPan/issues"><img src="https://img.shields.io/github/issues/TLCFEM/suanPan.svg?color=44cc11" alt="Issues"/></a>
</br>
<a href="https://chocolatey.org/packages/suanpan"><img src="https://img.shields.io/chocolatey/v/suanpan?color=44cc11" alt="Chocolatey"/></a>
<a href="https://scoop.sh/#/apps?q=suanpan"><img src="https://img.shields.io/scoop/v/suanpan?color=44cc11" alt="Scoop Version"/></a>
<a href="https://snapcraft.io/suanpan"><img src="https://snapcraft.io//suanpan/badge.svg" alt="Snap Store"/></a>
<a href="https://marketplace.visualstudio.com/items?itemName=tlc.suanpan"><img src="https://vsmarketplacebadges.dev/version-short/tlc.suanpan.svg" alt="VS Code Extension"/></a>
<a href="https://open-vsx.org/extension/tlc/suanpan"><img src="https://img.shields.io/open-vsx/v/tlc/suanpan?color=44cc11" alt="Open VSX Version"/></a>
</br>
<a href="https://github.com/TLCFEM/suanPan/releases"><img src="https://img.shields.io/github/downloads/TLCFEM/suanPan/total.svg?color=44cc11&label=github%20download" alt="GitHub Download"/></a>
<a href="https://hub.docker.com/r/tlcfem/suanpan/tags"><img src="https://img.shields.io/docker/pulls/tlcfem/suanpan?color=44cc11" alt="Docker Image"/></a>
<a href="https://flathub.org/apps/io.github.tlcfem.suanPan"><img src="https://img.shields.io/flathub/downloads/io.github.tlcfem.suanPan?label=flathub%20install" alt="Flathub"/></a>
<a href="https://chocolatey.org/packages/suanpan"><img src="https://img.shields.io/chocolatey/dt/suanpan?color=44cc11&label=choco%20install" alt="Chocolatey downloads"/></a>
</br>
<a href="https://github.com/TLCFEM/suanPan"><img src="https://img.shields.io/github/languages/count/TLCFEM/suanPan.svg?color=44cc11" alt="Language Count"/></a>
<a href="https://github.com/TLCFEM/suanPan"><img src="https://img.shields.io/github/languages/top/TLCFEM/suanPan.svg?color=44cc11&logo=c%2B%2B" alt="Main Language"/></a>
<a href="https://github.com/TLCFEM/suanPan"><img src="https://img.shields.io/github/languages/code-size/TLCFEM/suanPan.svg?color=44cc11" alt="Repository Size"/></a>
<a href="https://app.fossa.com/projects/git%2Bgithub.com%2FTLCFEM%2FsuanPan?ref=badge_shield"><img src="https://app.fossa.com/api/projects/git%2Bgithub.com%2FTLCFEM%2FsuanPan.svg?type=shield" alt="License Scan"/></a>
</p>

</div>

> [!IMPORTANT]
> - **Feature requests can be made by creating [new issues](https://github.com/TLCFEM/suanPan/issues/new/choose).**
> - Check out the VS Code [extension](https://marketplace.visualstudio.com/items?itemName=tlc.suanpan) for syntax highlighting and autocompletion.
> - Check out the [documentation](https://tlcfem.github.io/suanPan-manual/latest/SUMMARY/) for an overview of all available functionality.
> - Please star ⭐ the project!

---

## 📖 Table of Contents

- [suanPan](#suanpan)
  - [📖 Table of Contents](#-table-of-contents)
  - [Introduction](#introduction)
  - [✨ Features](#-features)
    - [At a Glance](#at-a-glance)
  - [🚀 Quick Start](#-quick-start)
  - [📥 Installation](#-installation)
    - [Windows](#windows)
      - [Binary Package](#binary-package)
      - [Chocolatey](#chocolatey)
      - [Scoop](#scoop)
    - [Code Signing Policy](#code-signing-policy)
    - [Linux](#linux)
      - [Snap](#snap)
      - [Flatpak](#flatpak)
    - [macOS](#macos)
    - [Docker](#docker)
    - [Other Platforms](#other-platforms)
  - [🛠 Automation \& Tooling](#-automation--tooling)
      - [VS Code](#vs-code)
      - [Sublime Text](#sublime-text)
  - [📚 Dependencies](#-dependencies)
  - [🔨 How To Compile](#-how-to-compile)
  - [🎉 Happy Modelling](#-happy-modelling)
  - [🤝 Contributing](#-contributing)
  - [📝 Citation](#-citation)
  - [⚖ Licence](#-licence)

---

## Introduction

[🧮 **suanPan**](https://tlcfem.github.io/suanPan/) is a finite element method (FEM) simulation platform for applications in fields such as solid mechanics and civil/structural/seismic engineering.
**suanPan** is written in modern, high-quality C++ and aims to provide an efficient, concise, flexible and reliable FEM simulation platform.

**suanPan** is partly inspired by popular (non-)commercial FEA packages such as [ABAQUS UNIFIED FEA](https://www.3ds.com/products-services/simulia/products/abaqus/), [ANSYS](http://www.ansys.com/) and [OpenSees](http://opensees.berkeley.edu/).

## ✨ Features

The highlights of **suanPan** are:

- ⚡ ***fast***, thread-safe and memory-safe
- 🧠 built with modern C++ language features
- 🌐 supports both shared-memory and distributed-memory parallelism
- 🖥 cross-platform with multi-arch [support](https://hub.docker.com/r/tlcfem/suanpan) (amd64 & arm64)
- 🧩 rich library of elements, materials and time-integration schemes
- 🔧 highly expressive and easily extensible

### At a Glance

| Domain          | What you get                                                                                                                                                                                      |
|:----------------|:--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| **Analysis**    | static, dynamic, arc-length, frequency, buckling and optimization steps                                                                                                                           |
| **Elements**    | beams, trusses, membranes, plates, shells, 3D solids, contact, joints, embedded, mass, springs and more                                                                                           |
| **Materials**   | elasticity, metal plasticity (von Mises/J2, Drucker–Prager, Cam-Clay, sand), concrete damage (CDP/CDPM2), orthotropic (Hoffman, Tsai–Wu, Hill), hysteresis, viscosity and **user-defined** models |
| **Sections**    | structural (I/H/T/box/circle), fibre, `NM` section models and code-based design (EU/US/NZ)                                                                                                        |
| **Constraints** | MPC, rigid/restitution walls, particle collision, embedding, node-line/facet and gap constraints                                                                                                  |
| **Integrators** | implicit (Newmark, generalized-α, Bathe, GSSSS) and explicit (Bathe, Tchamwa, GSSE, WAT2) schemes                                                                                                 |
| **Parallelism** | shared-memory (TBB), distributed-memory (MPI) and GPU acceleration (CUDA / MAGMA)                                                                                                                 |

> [!TIP]
> A complete, searchable catalogue of every command, element, material, section and solver lives in the [manual](https://tlcfem.github.io/suanPan-manual/latest/SUMMARY/).

## 🚀 Quick Start

Execute the application out of the box in a terminal using one of the following commands, depending on how the application was obtained.
See the details below.

```bash
# from the root of the Linux portable archive
./suanPan.sh
# for linux packages and snap
suanPan
# for flatpak
flatpak run io.github.tlcfem.suanPan

# for windows
# in the folder containing suanPan.exe
.\suanPan.exe
```

First-time users can use the `overview` command for a quick introduction.

```text
+--------------------------------------------------------+
|             ____             suanPan is an open source |
|   ___ _   _|  _ \ __ _ _ __     FEM framework (64-bit) |
|  / __| | | | |_) / _` | '_ \           Canopus (3.7.0) |
|  \__ \ |_| |  __/ (_| | | | |        by tlc @ c34df242 |
|  |___/\__,_|_|   \__,_|_| |_|      all rights reserved |
|                                 10.5281/zenodo.1285221 |
+--------------------------------------------------------+
|  https://github.com/TLCFEM/suanPan                     |
|  https://tlcfem.github.io/suanPan-manual/latest        |
+--------------------------------------------------------+
|  https://bit.ly/vsc-sp                                 |
+--------------------------------------------------------+

suanPan ~<> overview
```

Sample models are available for almost all models and commands.
Please check the `Example` folder for details.
Further details on how to run model files can be found [here](https://tlcfem.github.io/suanPan-manual/latest/Basic/Obtain/).

## 📥 Installation

> [!TIP]
> Daily debug builds can be downloaded via [this](https://tlcfem.top/suanpan/) page.

> [!WARNING]
> Only the 64-bit version is compiled.
> It is assumed that [**AVX2**](https://en.wikipedia.org/wiki/Advanced_Vector_Extensions) is available; if the program fails, please check whether your CPU supports AVX2.
> Alternatively, you can try the `no-avx` version.

### Windows

> [!NOTE]
> The dependencies are bundled with the archive.
> You may also install the VC++ redistributable [package](https://aka.ms/vs/17/release/vc_redist.x64.exe).
> If the application reports that a file such as `msvcp140.dll` is missing (unlikely), please install the redistributable package.

#### Binary Package

Binary archives are released on the [Releases](https://github.com/TLCFEM/suanPan/releases) page.
All are portable archives; simply unpack and run the application.

#### Chocolatey

Binaries compiled with Intel MKL and VTK are available on [Chocolatey](https://chocolatey.org/packages/suanpan). Please use the following command to install the package.

1. Follow the [instructions](https://chocolatey.org/install) to install Chocolatey.

2. Use the following command to install `suanPan`.

   ```ps
   choco install suanpan
   ```

3. It is recommended to use a modern terminal such as [Windows Terminal](https://github.com/microsoft/terminal) for better output display.

The Chocolatey repository available to you may not be up to date.
If the latest version is not available, please try alternatives such as portable binaries or Scoop.

<p align="center"><a href="https://asciinema.org/a/684063"><img src="Resource/choco.gif" alt="Installation Demo"></a></p>

#### Scoop

It is also possible to use [Scoop](https://scoop.sh/) to install the package.

1. Install [Scoop](https://scoop.sh/).

   ```ps
   Set-ExecutionPolicy RemoteSigned -scope CurrentUser
   iwr -useb get.scoop.sh | iex
   ```

2. Install `suanPan`.

   ```ps
   scoop install suanpan
   ```

### Code Signing Policy

[![SignPath](https://raw.githubusercontent.com/SignPath/fdn-website/refs/heads/main/docs/assets/logo.svg)](https://about.signpath.io/)

Free code signing provided by [SignPath.io](https://about.signpath.io/), certificate by [SignPath Foundation](https://signpath.org/).

This program will not transfer any information to other networked systems unless specifically requested by the user or by the person installing or operating it.

### Linux

Linux users are encouraged to obtain the binaries via `snap` or `flatpak`.

#### Snap

The snap supports visualisation via VTK and uses Intel MKL for linear algebra.
The `edge` channel is in sync with the `dev` branch.
The `stable` channel is in sync with the `master` branch.

[![Snap Store](https://snapcraft.io/static/images/badges/en/snap-store-black.svg)](https://snapcraft.io/suanpan)

<p align="center"><a href="https://asciinema.org/a/684061"><img src="Resource/snap.gif" alt="Installation Demo"></a></p>

#### Flatpak

Flatpak is also available if preferred.
The `beta` channel is in sync with the `dev` branch.
The `stable` channel is in sync with the `master` branch.

<a href='https://flathub.org/apps/details/io.github.tlcfem.suanPan'><img width='200' alt='Download on Flathub' src='https://flathub.org/api/badge?svg&locale=en'/></a>

```bash
# add repo
flatpak remote-add --if-not-exists flathub https://flathub.org/repo/flathub.flatpakrepo
# or the beta channel
# flatpak remote-add --if-not-exists flathub-beta https://flathub.org/beta-repo/flathub-beta.flatpakrepo
# install
flatpak install suanPan
# define alias
echo "alias suanpan=\"flatpak run io.github.tlcfem.suanPan --\"" >> ~/.bashrc
```

### macOS

The portable binary archives are provided for macOS 14 and 15 on both `amd64` and `arm64` architectures.
The archives are self-contained and can also be run on earlier versions of macOS.

> [!CAUTION]
> The binaries are **not** signed.
> It is necessary to run `sudo xattr -dr com.apple.quarantine <downloaded/archive/folder>` to remove the extended attribute.
>
> ```bash
> DOWNLOAD_URL="https://github.com/TLCFEM/suanPan/releases/download/suanPan-v3.9.3/suanPan-macos-15-amd64-openblas-avx.tar.gz"
> curl -L "$DOWNLOAD_URL" -o suanPan-latest.tar.gz
> mkdir -p suanPan && tar -xzf suanPan-latest.tar.gz -C suanPan && cd suanPan
> sudo xattr -dr com.apple.quarantine .
> ./suanPan.sh
> ```
>
> The download link should be replaced with one appropriate for your system and requirements.

### Docker

It is also possible to compile the package via Docker. Check the Dockerfiles under the `Script` folder; for any questions, please open an issue.

You can also pull the image directly.
Using [Docker Hub](https://hub.docker.com/r/tlcfem/suanpan):

```bash
docker pull tlcfem/suanpan
```

Using [GitHub Container Registry](https://github.com/TLCFEM/suanPan/pkgs/container/suanpan):

```bash
docker pull ghcr.io/tlcfem/suanpan
```

### Other Platforms

Precompiled binaries are provided via CI/CD on macOS, Windows, and Ubuntu.
Please download the file from the [release](https://github.com/TLCFEM/suanPan/releases) page.

A few flavors are available:

1. `vtk` --- visualisation support is enabled; this allows you to record VTK files for postprocessing, although OpenGL may be missing on server systems
2. `mkl` --- linear algebra operations are offloaded to MKL, which gives the best performance on Intel chips
3. `openblas` --- linear algebra operations are offloaded to OpenBLAS, which may outperform MKL on AMD platforms
4. `aocl` --- linear algebra operations are offloaded to AOCL, which is optimized for AMD platforms
5. `no-avx` --- AVX2 support is disabled, which is useful for older CPUs that do not support AVX2 instructions
6. `win-gcc` --- GCC is used to compile the binary
7. `win` --- MSVC is used to compile the binary

Advanced users can compile the program from source to enable GPU-based solvers, which require an available [CUDA](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/) and/or [MAGMA](https://icl.utk.edu/magma/) library.

## 🛠 Automation & Tooling

#### VS Code

The VS Code extension is available [here](https://marketplace.visualstudio.com/items?itemName=tlc.suanpan).
It provides syntax highlighting and autocompletion, and can run models using the specified executable or Docker container.

#### Sublime Text

On Windows, a batch file named `AddAssociation.bat` is provided in the archive.
It sets up file associations and prepares a suitable working environment (build system, autocompletion, highlighting) for [Sublime Text](https://www.sublimetext.com/).
It also adds file associations for `.sp` and `.supan` files; please run `AddAssociation.bat` with administrator privileges.
Autocompletion and syntax highlighting files for [Sublime Text](https://www.sublimetext.com/) are also provided.
Please install Sublime Text first and then execute the batch file with administrator privileges.

The Linux and macOS portable archives include `suanPan.sh` and the Sublime Text files. DEB and RPM packages omit them.

```bash
./suanPan.sh --install
```

The above command adds Sublime Text autocompletion and syntax highlighting files to the appropriate location if the Sublime Text configuration folder is found.
It also adds a `suanpan` command alias to `~/.local/bin` and a desktop file to `~/.local/share/applications`.

## 📚 Dependencies

Additional libraries used in **suanPan** are listed below.

<details>
<summary>Click to expand the full dependency list</summary>

- [**AMD Optimizing CPU Libraries (AOCL)**](https://www.amd.com/en/developer/aocl.html) version 6.0
- [**ARPACK**](https://github.com/opencollab/arpack-ng)
- [**Armadillo**](http://arma.sourceforge.net/) version 15.8.0
- [**CUDA**](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/) version 12.9
- [**Catch2**](https://github.com/catchorg/Catch2) version 3.16.1
- [**FEAST**](http://www.feast-solver.org/) version 4.0
- [**HDF5**](https://www.hdfgroup.org/solutions/hdf5/) version 2.3.1
- [**MAGMA**](https://icl.utk.edu/magma/) version 2.10.0
- [**OpenBLAS**](https://github.com/xianyi/OpenBLAS) version 0.3.34
- [**SPIKE**](http://www.spike-solver.org/) version 1.0
- [**SuperLU MT**](https://portal.nersc.gov/project/sparse/superlu/) version 4.0.0
- [**SuperLU**](https://portal.nersc.gov/project/sparse/superlu/) version 7.0.1
- [**TBB** Threading Building Blocks](https://github.com/oneapi-src/oneTBB) version 2023.1.0
- [**VTK**](https://vtk.org/) version 9.7.3
- [**argparse**](https://github.com/p-ranav/argparse)
- [**cpp-linenoise**](https://github.com/yhirose/cpp-linenoise)
- [**exprtk**](https://github.com/ArashPartow/exprtk) version 0.0.3
- [**ezp**](https://github.com/TLCFEM/ezp)
- [**fmt**](https://github.com/fmtlib/fmt) version 12.2.1
- [**magic_enum**](https://github.com/Neargye/magic_enum) version 0.10.0
- [**oneMKL**](https://software.intel.com/content/www/us/en/develop/tools/oneapi/components/onemkl.html) version 2026.2.2
- [**whereami**](https://github.com/gpakosz/whereami)

</details>

## 🔨 How To Compile

Please refer to the corresponding [page](https://tlcfem.github.io/suanPan-manual/latest/Basic/Compile/) in the manual for details.

## 🎉 Happy Modelling

![an example simulation of particle collision](Resource/particle-collision.gif)

## 🤝 Contributing

Contributions of all kinds are welcome — bug reports, feature requests, documentation improvements and pull requests.
Please read the [contribution guide](CONTRIBUTING.md) before opening a pull request, and feel free to start a [discussion](https://github.com/TLCFEM/suanPan/issues/new/choose) for larger changes.

## 📝 Citation

If **suanPan** contributes to your research, please cite it using the metadata in [`CITATION.cff`](CITATION.cff):

```bibtex
@software{suanPan,
  author    = {Chang, Theodore},
  title     = {suanPan --- An Open Source, Parallel and Heterogeneous Finite Element Analysis Framework},
  doi       = {10.5281/zenodo.1285221},
  url       = {https://github.com/TLCFEM/suanPan},
  license   = {GPL-3.0}
}
```

## ⚖ Licence

Distributed under the **GNU General Public License v3.0 or later**.

[![FOSSA Status](https://app.fossa.com/api/projects/git%2Bgithub.com%2FTLCFEM%2FsuanPan.svg?type=large)](https://app.fossa.com/projects/git%2Bgithub.com%2FTLCFEM%2FsuanPan?ref=badge_large)

<div align="center">

**[⬆ back to top](#suanpan)**

</div>
