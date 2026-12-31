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

# Changelog

## version 4.4.1

1. add `UniformDisplacement` constraint and command [#442](https://github.com/TLCFEM/suanPan/pull/442)
2. improve `RCM` reordering to reduce bandwidth [#443](https://github.com/TLCFEM/suanPan/pull/443)
3. use `expm1` and `log1p` for numerically stable updates in material models and response spectrum computation [#446](https://github.com/TLCFEM/suanPan/pull/446)
4. fix tensor edge cases and improve dual basis computation [#447](https://github.com/TLCFEM/suanPan/pull/447)
5. add group-based `GroupUniformDisplacement` constraint [#451](https://github.com/TLCFEM/suanPan/pull/451)
6. update `Armadillo` to version `15.8.1` [#452](https://github.com/TLCFEM/suanPan/pull/452), `VTK` to `9.7.3`, `HDF5` to `2.3.1` and `TBB` to `2023.3.0`
7. add Android/Termux build support and Termux `DEB` packaging, and report `NEON` instruction set in ARM version information [#453](https://github.com/TLCFEM/suanPan/pull/453) [#454](https://github.com/TLCFEM/suanPan/pull/454)
8. extend `reset` command to reset warning and error counters in addition to model state [#455](https://github.com/TLCFEM/suanPan/pull/455)
9. report coarse-grained runtime statistics including preprocessing and postprocessing stages
10. add initial condition consistency check and warning for dynamic integrators [#456](https://github.com/TLCFEM/suanPan/pull/456)
11. complete and harden `VTK` element visualisation with support for additional elements and correct cell point ordering [#457](https://github.com/TLCFEM/suanPan/pull/457)
12. complete consistent mass and body force formulations for solid, membrane, plate and shell elements, including axisymmetric elements and exact mass matrices for `C3D4` and `CP3` [#461](https://github.com/TLCFEM/suanPan/pull/461) [#462](https://github.com/TLCFEM/suanPan/pull/462)
13. fix miscellaneous element and integration issues, including mass matrices in `Allman`, `SGCMQ`, `CIN3D8`, `CP6`, `T2DL`, `T3DL` and `B2DL`, and volume and shape function assembly in `C3D4` and `PatchCube`
14. resume progressive analysis from completed steps
15. improve self-updater and exit `suanPan` when an update is pending
16. fix the recentering of asymmetric `ISection2DC` and `ISection3DC` sections, where the bottom flange contribution was added instead of subtracted, and recenter catalogue I-sections of `US2DC`/`US3DC` consistently
17. fix `Homogeneous` shell sections, where the initial plate stiffness was overwritten by the membrane stiffness and the through-thickness Jacobian was missing, so that membrane and plate stiffness integrate to `t K` and `t^3/12 K`, and add section eccentricity tests
18. apply catalogue T-section scaling with explicit offsets and correct solid circular section integration for axial and bending response
19. make `Cell3DOS::get_eccentricity()` return the negated cell location like `Cell2D` and `Cell3D`. Cell input coordinates and forces are unchanged
20. use the full integration plan for low-order section inputs, restore committed forces and moments when a trial deformation is withdrawn, and avoid duplicate layers when reinitializing homogeneous shells
21. correct weak-axis bending in `B31OS` and the rotation of spatial beam forces, stiffness and mass in linear transformations
22. pair opposite `Circle3D` fibres for nonlinear bending
23. remove the unused eccentricity constructor parameter, member and accessors from `SectionShell`

## version 4.4

1. (**breaking**) pass the object tag as an additional argument to C++ external module creation functions and update module signatures accordingly
2. add `ModalRecorder` for modal properties and `ModalForceRecorder` for nodal and elemental modal elastic forces [#395](https://github.com/TLCFEM/suanPan/pull/395) [#396](https://github.com/TLCFEM/suanPan/pull/396)
3. merge distributed `HDF5` recorder outputs into a single file and remove per-rank files after successful combination [#397](https://github.com/TLCFEM/suanPan/pull/397)
4. improve convergence and robustness of `DafaliasManzari` and `SimpleSand` models with backtracking line search, tension handling and pressure regularization [#400](https://github.com/TLCFEM/suanPan/pull/400) [#401](https://github.com/TLCFEM/suanPan/pull/401) [#402](https://github.com/TLCFEM/suanPan/pull/402) [#403](https://github.com/TLCFEM/suanPan/pull/403) [#404](https://github.com/TLCFEM/suanPan/pull/404)
5. fix non-deviatoric plastic correction in `YLD0418P` return mapping [#399](https://github.com/TLCFEM/suanPan/pull/399)
6. fix the body force matrix formulation in `SGCMQ` and improve the stability of `DuncanSelig` local iteration, regularizing moduli beyond failure [#412](https://github.com/TLCFEM/suanPan/pull/412)
7. stabilize return mapping by limiting the hardening increment in `CDPM2`, guarding the plastic multiplier in `NonlinearCamClay`, and fixing the rank-deficient tension-cap tangent
8. implement a GPU-based `SPIKE` solver, add determinant computation and sign support for `SPIKE` matrices, and make auto-tuning thread-safe and deterministic [#416](https://github.com/TLCFEM/suanPan/pull/416) [#417](https://github.com/TLCFEM/suanPan/pull/417)
9. add `FEAST` and `PFEAST` eigensolver interfaces with wrappers, plus wrappers for `ARPACK`, `FEAST` and `PARPACK` eigenvalue solvers [#414](https://github.com/TLCFEM/suanPan/pull/414)
10. enhance the oneMKL `FGMRES` wrapper [#415](https://github.com/TLCFEM/suanPan/pull/415)
11. add adjusted steel section registries `US2DA`, `US3DA`, `US2DAC`, `US3DAC`, `EU2DA`, `EU3DA`, `NZ2DA` and `NZ3DA`, with dimensions optimized against tabulated `AISC`, `EN 10365` and NZ properties, as well as `UB`, `UC` and `UBP` section registries
12. update `Armadillo` to version `15.8.0`, `VTK` to `9.7.2` and `magic_enum` to `0.10.0`, add the `GSPIKE` dependency, and update the `CUDA` base image
13. fix `FullMatCUDA` precision and `MAGMA` band matrix handling [#423](https://github.com/TLCFEM/suanPan/pull/423)
14. add `AOCL` support on Linux [#424](https://github.com/TLCFEM/suanPan/pull/424)
15. add determinant sign support to distributed `MetaMat` classes and enable arc-length analysis for distributed builds
16. improve the default `LIS` solver configuration to use `FGMRES` with `ILUT` preconditioning
17. add 64-bit indexing support for `FEAST` and MPI builds, and fix distributed recording to process only local elements and reduce global quantities across ranks [#440](https://github.com/TLCFEM/suanPan/pull/440)
18. fix `NZStrongMotion` to handle unloaded data gracefully

## version 4.3

1. fix the tangent stiffness matrix formulation in GCMQ element [#389](https://github.com/TLCFEM/suanPan/pull/389)
2. bump up various dependencies
3. bug fixes
4. introduce [cpp-linenoise](https://github.com/yhirose/cpp-linenoise) in CLI mode

## version 4.2

1. (**breaking**) change the behaviour of criterion DoF tokens, similar to the change made in v4.0, use explicit tokens for unconventional DoFs [#368](https://github.com/TLCFEM/suanPan/pull/368)
2. reduce memory footprint by isolating couple stress implementation [#378](https://github.com/TLCFEM/suanPan/pull/378)
3. update `Armadillo` to version `15.6.0`
4. update `VTK` to version `9.7.0`
5. improve robustness of CDP concrete model

## version 4.1.1

1. update `MinGW-w64` with UCRT and GCC 15.3.0, see SDK [link](https://github.com/brechtsanders/winlibs_mingw/releases/download/15.3.0posix-14.0.0-ucrt-r1/winlibs-x86_64-posix-seh-gcc-15.3.0-mingw-w64ucrt-14.0.0-r1.7z)
2. deprecate `macos-14` runners and default to `macos-15`
3. default to `windows-2025` and Visual Studio 2026 toolkit
4. update `Armadillo` to version `15.4.1`
5. update `tbb` to version `v2023.1.0`
6. update `OpenBLAS` to version `0.3.34`
7. fix `TableCDP` implementation [#360](https://github.com/TLCFEM/suanPan/pull/360) with a robust handling of tables

## version 4.1

1. add global uniform/universal damping model `UDDNewmark` [#348](https://github.com/TLCFEM/suanPan/pull/348)
2. bump up various dependencies
3. add `SP_ENABLE_ARMA_SMALL_MEMORY` flag to optimize memory footprint
4. extend `(S)GCMQ` to accept an additional objective length parameter [#355](https://github.com/TLCFEM/suanPan/pull/355)
5. add support to define variables/macros via `variable` command [#356](https://github.com/TLCFEM/suanPan/pull/356)

## version 4.0

1. (**breaking**) change the behaviour of constraint DoF tokens, natural ordering (1, 2, 3, etc.) may break in this version, use explicit tokens for unconventional DoFs
2. fix implementation of UDL [#317](https://github.com/TLCFEM/suanPan/pull/317)
3. bump up various dependencies
4. add `Balloon` models for metals

## version 3.9

1. fix computation of elasticity matrix in orthotropic materials [#280](https://github.com/TLCFEM/suanPan/pull/280)
2. update `Armadillo` to version `15.0.1`
3. update `Catch2` to version `3.10.0`
4. update `VTK` to version `9.5.1`
5. add `YLD0418P` anisotropic yield material [#281](https://github.com/TLCFEM/suanPan/pull/281) [#282](https://github.com/TLCFEM/suanPan/pull/282)
6. add Tsai-Wu failure criterion for orthotropic materials

## version 3.8

1. add optional hourglassing control for `CP4R` and `C3D8R` elements
2. add `Prestrain` wrapper for uniaxial materials to apply prestrain [#266](https://github.com/TLCFEM/suanPan/pull/266)
3. add `GERKN` generalized explicit RKN time integration [#268](https://github.com/TLCFEM/suanPan/pull/268)
4. add `GSSE` explicit time integration [#274](https://github.com/TLCFEM/suanPan/pull/274)
5. fix improper detection of linear systems [#270](https://github.com/TLCFEM/suanPan/pull/270)
6. fix wrong corrector in explicit Bathe time integration [#272](https://github.com/TLCFEM/suanPan/pull/272)
7. improve numerical integration stability and robustness of various material models
8. update `OpenBLAS` to version `0.3.30`
9. fix damage variable output in `TimberPD` [#276](https://github.com/TLCFEM/suanPan/pull/276)

## version 3.7

1. update `Armadillo` to version `14.4.1`
2. (**breaking**) remove general iterative solvers [#250](https://github.com/TLCFEM/suanPan/pull/250)
3. remove `MUMPS` and `lis` solvers for single-node binaries
4. update `MinGW-w64` with UCRT and GCC 13.3.0, see SDK [link](https://github.com/brechtsanders/winlibs_mingw/releases/download/13.3.0posix-11.0.1-ucrt-r1/winlibs-x86_64-posix-seh-gcc-13.3.0-mingw-w64ucrt-11.0.1-r1.7z)
5. add cluster support [#253](https://github.com/TLCFEM/suanPan/pull/253)
6. (**breaking**) refactor argument parser, some arguments are changed [#257](https://github.com/TLCFEM/suanPan/pull/257)

## version 3.6

1. add `AFCO1D` material with strain memory [#217](https://github.com/TLCFEM/suanPan/pull/217)
2. update `Catch2` to version `3.7.1`
3. add `Subloading1D` material [#219](https://github.com/TLCFEM/suanPan/pull/219)
4. add `Subloading~~Metal~~` material [#221](https://github.com/TLCFEM/suanPan/pull/221)
5. add `arm64` build
6. update `Armadillo` to version `14.2.3`
7. update `VTK` to version `9.4.0`
8. update `HDF5` to version `1.14.5`
9. update `OpenBLAS` to version `0.3.29`
10. revise US and EU section database
11. add support of `AMD Optimizing CPU Libraries (AOCL)` on linux
12. update `TBB` to version `2022.0.0`

## version 3.5

1. add `MaxForce` constraint [#204](https://github.com/TLCFEM/suanPan/pull/204)
2. update `Armadillo` to version `14.0.2`
3. update `OpenBLAS` to version `0.3.28`
4. update `Catch2` to version `3.7.0`
5. revise stiffness matrix formulation in shell elements [#208](https://github.com/TLCFEM/suanPan/pull/208)
6. add dev containers for easier DE setup

## version 3.4

1. update `Armadillo` to version `12.8.2` [#193](https://github.com/TLCFEM/suanPan/pull/193)
2. plane strain Duncan-Selig soil model [#195](https://github.com/TLCFEM/suanPan/pull/195)
3. update `Catch2` to version `3.5.4`
4. update `TBB` to version `2021.12.0` [#199](https://github.com/TLCFEM/suanPan/pull/199)
5. update `MUMPS` to version `5.7.1` [#202](https://github.com/TLCFEM/suanPan/pull/202)

## version 3.3

1. (**breaking**) revise syntax for `ConcreteTsai`, `Concrete21` and `Concrete22` using a more consistent definition
2. fix tangent stiffness in `ConcreteK4` model [#171](https://github.com/TLCFEM/suanPan/pull/171)
3. update `OpenBLAS` to version `0.3.25`
4. update `SuperLU` to version `6.0.1`
5. better `RCM` algorithm that may result in a smaller bandwidth, thus, potentially more efficient
   solving [#175](https://github.com/TLCFEM/suanPan/pull/175)
6. update `Armadillo` to version `12.6.7` [#180](https://github.com/TLCFEM/suanPan/pull/180)
7. enable lazy evaluation and avoid temporary global matrices, faster dynamic
   analysis [#183](https://github.com/TLCFEM/suanPan/pull/183)
8. bugfixes: [#185](https://github.com/TLCFEM/suanPan/pull/185)
9. update `Catch2` to version `3.5.2`
10. update `fmt` to version `10.2.1`
11. add nonviscous damping: `NonviscousNewmark` (global level integrator), `ElementalNonviscous` (element level
    modifier) and `Nonviscous01` (material level model)

## version 3.2

1. revise uniaxial universal damage models [#153](https://github.com/TLCFEM/suanPan/pull/153)
2. update `OpenBLAS` to version `0.3.24`
3. add a new uniaxial concrete model `ConcreteK4` [#155](https://github.com/TLCFEM/suanPan/pull/155)
4. add beam element for arbitrary thin-/thick-walled open/close section with torsion and
   warping `B31OS` [#159](https://github.com/TLCFEM/suanPan/pull/159)
5. better local iteration convergence criterion [#161](https://github.com/TLCFEM/suanPan/pull/161)
6. `B31OS` and `EB31OS` associated transformations `B3DOSL`, `B3DOSC`; sections, `Fibre3DOS`, `Cell3DOS`; material
   wrappers `OS146`, `OS146S`
7. add elemental damping using Lee's model
8. support Lode angle in CDPM2 [#163](https://github.com/TLCFEM/suanPan/pull/163)
9. add `AICN` cubic Newton solver [#165](https://github.com/TLCFEM/suanPan/pull/165)
10. remove `Bilinear2D` material, use `PlaneStress`/`PlaneStrain` wrapper and `BilinearJ2` 3D model instead

## version 3.1

1. iterative solvers by the Lis library [#145](https://github.com/TLCFEM/suanPan/pull/145)
2. update `Armadillo` to version `12.6.3` [#149](https://github.com/TLCFEM/suanPan/pull/149)
3. add `TimberPD` 3D material for timber [#151](https://github.com/TLCFEM/suanPan/pull/151)

## version 3.0

1. add experimental `MAGMA` based GPU sparse solver [#123](https://github.com/TLCFEM/suanPan/pull/123)
2. add nonlinear transformation for shell elements [#124](https://github.com/TLCFEM/suanPan/pull/124)
3. update `VTK` to version `9.2.6`
4. add `CustomNodeGroup` [#126](https://github.com/TLCFEM/suanPan/pull/126)
5. add `TranslationConnector` [#127](https://github.com/TLCFEM/suanPan/pull/127)
6. add `CustomAmplitude` [#129](https://github.com/TLCFEM/suanPan/pull/129)
7. update `Armadillo` to version `12.2` [#134](https://github.com/TLCFEM/suanPan/pull/134)
8. add `AsymmElastic1D` [#135](https://github.com/TLCFEM/suanPan/pull/135)
9. update `TBB` to version `2021.9.0`
10. update `MUMPS` to version `5.6.0`

## version 2.9

1. matrix optimisation
2. update `Catch2` to version `3.3.1`
3. update `TBB` to version `2021.8.0`
4. add mixed precision algorithm for `MUMPS` solver [#119](https://github.com/TLCFEM/suanPan/pull/119)
5. add `CustomDegradation`, `CustomGurson` and `CustomGurson1D` models
6. update `Armadillo` to version `12.0` [#121](https://github.com/TLCFEM/suanPan/pull/121)

## version 2.8

1. better on screen display with the `fmt` library [#99](https://github.com/TLCFEM/suanPan/pull/99)
2. add command `overview`
3. update `OpenBLAS` to version `0.3.21`
4. add Euler buckling load check for `T2D2` [#104](https://github.com/TLCFEM/suanPan/pull/104)
5. speed-up analysis with visualisation recorder [#102](https://github.com/TLCFEM/suanPan/pull/102)
6. update `VTK` to version `9.2.5`
7. add `Expression` to support custom function definition [#105](https://github.com/TLCFEM/suanPan/pull/105)
8. add `CustomMises1D`, `CustomCC`, `CustomCDP`, `CustomDP`, `CustomJ2` and `CustomHoffman` models

## version 2.7

1. optimise assembling of symmetric global matrices [#79](https://github.com/TLCFEM/suanPan/pull/79)
2. extend `BatheTwoStep` to allow customisation of spectral radius [#81](https://github.com/TLCFEM/suanPan/pull/81) and
   sub-step size [#82](https://github.com/TLCFEM/suanPan/pull/82)
3. update `Catch2` to version `2.13.10`
4. update `Armadillo` to version `11.4`
5. update modern `Arpack` [#94](https://github.com/TLCFEM/suanPan/pull/94)
6. add `Tchamwa` [#88](https://github.com/TLCFEM/suanPan/pull/88),
   `BatheExplicit` [#90](https://github.com/TLCFEM/suanPan/pull/90)
   and `GeneralisedAlphaExplicit` [#93](https://github.com/TLCFEM/suanPan/pull/93) explicit time integration methods
7. add `OALTS` two-step implicit time integration method [#92](https://github.com/TLCFEM/suanPan/pull/92)
8. add `Sinh1D` and `Tanh1D` nonlinear elastic 1D material
9. add `linear_system` flag to speed up linear system analysis

## version 2.6.1

1. add `-nu` (`--noupdate`) flag to skip check of new version on startup
2. fix issue [#74](https://github.com/TLCFEM/suanPan/issues/74)

## version 2.6

1. update `MKL` to version `2022.2.0`
2. update `TBB` to version `2021.7.0`
3. update `VTK` to version `9.2.2`
4. add docker images and docker build scripts
5. add `TabularSpline` amplitude that uses cubic spline interpolation
6. add `upsampling` command to upsample time series data
7. add `sdof_response` command to compute response of single degree of freedom system
8. add `response_spectrum` command to compute response spectrum for given ground motion

## version 2.5

1. reformulate NM sections, add `NMB21E` element with end moment release
2. add couple stress membranes `CST3`, `CST6`, `CSM4-8`
3. add universal iterative solvers `BiCGSTAB` and `GMRES`, and preconditioners `Jacobi` and `ILU`
4. add support for `icx` and `ifx` compilers, add support for `clang` on linux
5. fix a bug in `GSSSS` with loads are applied as support motions, add `GSSSSOptimal` scheme
6. add `MassPoint2D` and `MassPoint3D` elements

## version 2.4

1. add `RestitutionWall` constraint which conserves momentum and energy
2. add `benchmark` command to benchmark platform
3. constraints and loads are processed in a fully parallelized manner
4. add 3D viscous damper `Damper03` and `Damper04`
5. bugfixes

## version 2.3

1. update `Armadillo` to version 11.0
2. relocate history record file under home folder
3. add `GSSSS` integrator
4. `LeeNewmark` now supports `PARDISO`, `CUDA` and `FGMRES` solvers
5. move to `C++20`, need `GCC 10.3.0`, `Clang 13.0.1`, `MSVC 14.31`
6. add `MOMENTUM` to record system momentum
7. use non-iterative algorithm for force based beams `F21`, `F21H` and `F31`

## version 2.2

1. add `example` command to showcase the creation of a simple model
2. update `VTK` to version 9.1.0
3. add `LogicAND`, `LogicOR` and `LogicXOR` convergers to use multiple criteria
4. update `oneMKL` to `2022.0.3` on Windows
5. move to `VS2022`

## version 2.1

1. update `Armadillo` to version 10.8
2. add recorder tag to recorded files, remove timestamp for hdf5 files, easier to manage different recorders
3. several minor bugfixes
4. improve `LeeNewmark` and `LeeNewmarkFull` performance
5. correct multithreaded `SuperLU` implementation, change default number of threads to 10
6. bugfixes regarding sparse matrix representation

## version 2.0

1. fix a bug in elastic stiffness in CDP model
2. add porous media plane strain elements `PCPE4UC`, `PCPE8UC`, `PCPE4DC`, `PCPE8DC`
3. add N-M interaction enabled beam element `NMB31` and `NMB21`
4. add N-M interaction enabled section `NM2D1`, `NM3D1` (elastic) and `NM2D2`, `NM3D2` (inelastic)
5. (**breaking**) change Rayleigh damping related syntax to include tangent stiffness term
6. add different stiffness types to `LeeNewmarkFull`, add support of geometry nonlinearity
7. revise section definition
8. add `B3DC` corotational formulation support to 3D beams

## version 1.9

1. update `Armadillo` to version 10.7
2. update `TBB` version 2021.4.0
3. add `FGMRES` iterative solver
4. switch to `core20` on snap
5. fix the visualisation bug with installation via snap
6. add `LineUDL2D` and `LineUDL3D` loads

## version 1.8

1. add `PlaneSymmetric13` and `PlaneSymmetric23` wrappers
2. add `CoulombFriction` material
3. update `Armadillo` to version 10.6

## version 1.7

1. revise `SimpleSand` model
2. add `DafaliasManzari` sand model
3. add `materialtestbystrainhistory` and `materialtestbystresshistory` utility functions
4. bugfix: potential racing in initialising reference dof, change to serial initialisation
5. bugfix: wrong update of plastic strain in `CDP` model
6. add `CDPM2` model with isotropic damage

## version 1.6

1. add `terminal` command and `output_folder` setting
2. some minor updates

## version 1.5

1. add `scoop` support
2. add `Contact3D` 3D node-triangular facet contact element
3. add `NodeLine` and `NodeFacet` contact constraint
4. add `Sleeve2D`, `Sleeve3D`, `MaxGap2D` and `MaxGap3D` constraint
5. update `OpenBLAS` to version 0.3.15
6. update `Material` class to accommodate couple stress related quantities

## version 1.4

1. add `R2D2` and `R3D2` alias for fixed length constraint
2. add `MinGap2D` and `MinGap3D` inequality constraints
3. add `SupportMotion` loads, including `SupportDisplacement`, `SupportVelocity` and `SupportAcceleration`
4. update `Armadillo` to version 10.4
5. add functionality to check new version
6. add `FEAST` solver
7. improve mixed precision solver performance
8. add `CUDA` solver for dense matrix

## version 1.3

1. update handling of constraints and loads
2. store commands in backup file in CLI mode
3. add `FixedLength2D` and `FixedLength3D` nonlinear constraints
4. improve handling of constraints in dynamic analysis
5. add `NLE1D01` model
6. minor bugfixes

## version 1.2

1. remove dependency on `MAGMA`, now `CUDA` is directly used as the GPU solver
2. add `PARDISO` sparse solver
3. upgrade to `Intel oneAPI Toolkit`
4. add C interface material model
5. remove all reinforced elements, reinforcement can be handled by material models

## version 1.1

1. add phase field enabled elements: `DCP3`, `DCP4`, `DC3D4`, `DC3D8` elements
2. add support to record nodal damping/inertial force `DF` and `IF`
3. add regularized `Yeoh` model for compressible rubbers
4. improve stability of `RambergOsgood` model
5. add `LeeNewmarkFull` damping model, improve performance of `LeeNewmark` damping model
6. add shared memory `SuperLU` solver
7. add `Spike` solver for banded matrices
8. add displacement based beam element with end moment release: `B21EL` and `B21EH` elements
9. correct name of `Kelvin` model

## version 1.0

1. initial release
