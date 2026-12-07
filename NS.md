# Namespace Restructuring Plan (revised)

## 1. Executive summary

The project has almost no deliberate namespace structure. Out of 973 first-party
`.h`, `.hpp` and `.cpp` files, only 51 contain a namespace declaration, and 35 of
those declarations are internal anonymous namespaces. Roughly 697 distinct
class, struct and enum names live directly in the global namespace.

An earlier draft proposed moving every model type into a module namespace such as
`suanpan::element`, `suanpan::material`, `suanpan::section` and
`suanpan::solver`. **This revision drops that part of the plan.** The model
classes are the public vocabulary of the project: `Element`, `B21`, `Material`,
`Elastic1D`, `Section`, `Rectangle2D`, `Solver`, `Newmark`, `Step`, `Load`,
`Constraint`, `Recorder`, `Node`, `DomainBase` and friends should stay short and
should stay in the global namespace.

What remains worth fixing is the other half of the problem:

* several utility namespaces (`tensor`, `transform`, `shape`, `interpolation`,
  `area`, `hdf5`, `external_module`) are peers of `suanpan` at global scope;
* many utility functions (`brent`, `ridders`, `eig_solve`, `save_result`,
  `upsampling`, `argument_parser`, `get_input`, ...) are global;
* closely related helpers are therefore scattered between `suanpan`, bare global
  namespaces and the global namespace itself.

The revised goal is therefore:

* keep model classes global;
* move self-contained utility families under the existing `suanpan` root;
* keep namespace depth at most three (`suanpan::utility` or
  `suanpan::utility::subfamily`);
* use short names such as `suanpan::tensor`, `suanpan::math`,
  `suanpan::resampling`, `suanpan::cli`;
* keep model call sites like `B21`, `Elastic1D`, `Newmark` unchanged.

This removes the riskiest parts of the previous draft. `DomainBase` template
specialisations, `StorageType<T>`, `MetaMat`/`Factory` ADL, friend functions of
`Element`/`Load`/`Bead`/`Domain`, and the external-module ABI no longer need to
move because the classes they belong to no longer move.

---

## 2. Scope decision

### 2.1 What stays in the global namespace

The following are deliberately **not** namespaced.

| Area | Representative names | Reason |
| --- | --- | --- |
| Domain and model objects | `DomainBase`, `Domain`, `Node`, `Bead`, `Group`, `ConditionalModifier`, `ExternalModule`, `Statistics` | Core model vocabulary. Used by every module and by external modules. |
| Element hierarchy | `Element`, `ElementBase`, `ElementTemplate`, `Distributed`, `MappingDOF`, `MaterialElement`, `SectionElement`, `DataElement`, all concrete elements (`B21`, `C3D8`, `CP4`, ...) | Public model vocabulary. Class names are already unique and readable. |
| Element utilities that are model bases | `Orientation`, `Patch`, `MaterialPatch*`, `SectionPatch*`, `vtkBase` | Base classes of model objects. Moving them only adds qualification to inheritance lists. |
| Material hierarchy | `Material`, `MaterialType`, `MaterialTester`, `Material1D/2D/3D/OS`, `CoupleMaterial`, all concrete materials | Same as elements. |
| Section hierarchy | `Section`, `SectionType`, `Fibre`, `SectionTester`, `Section1D/2D/3D/NM/OS/Shell`, all concrete sections | Same as elements. |
| Constraint hierarchy | `Constraint`, `BC`, `PenaltyBC`, `MultiplierBC`, `MPC`, `Criterion`, `Interaction`, all concrete constraints/criteria/interactions | Same as elements. |
| Load hierarchy | `Load`, `BodyForce`, `LineUDL`, `NodalForce`, `SupportMotion`, `Amplitude`, all amplitudes | Same as elements. |
| Recorder hierarchy | `Recorder`, `OutputType`, all recorders | `OutputType` is shared vocabulary across 233 files. |
| Solver and integrator hierarchy | `Solver`, `Newton`, `BFGS`, `AICN`, `MPDC`, `Ramm`, `Arnoldi`, `FEAST`, `Integrator`, `Newmark`, `Bathe`, `LeeNewmark`, ... | Same as elements. |
| Step hierarchy | `Step`, `Static`, `Dynamic`, `Buckle`, `Frequency`, `Optimization`, `ArcLength` | Same as elements. |
| Other model services | `Converger`, `Modifier`, `Database`, `HDF` | Same as elements. |
| Linear algebra foundation | `Factory`, `MetaMat`, `DenseMat`, `SparseMat`, `triplet_form`, `csr_form`, `csc_form`, `SolverType`, `AnalysisType`, `StorageScheme`, `Precision` | `MetaMat` operators rely on ADL. Keeping the family together avoids moving every operator and every overload. |
| Object tags and storage | `Tag`, `CopyableTag`, `UniqueTag`, `Storage`, `StorageType`, `ResourceHolder` | Base classes and type-erased registries tied to the model classes. `ResourceHolder` is a base of 38 model headers. |
| Parser infrastructure | `TokenRegistry` | Generic registry used by both object parsers and the command dispatcher. |
| Numerical vocabulary | `IntegrationPlan` | Used unqualified in 59 element files. It is a shared numerical type, not a model object, but moving it would add noise without clarifying ownership. |
| Domain-managed expressions | `Expression`, `SimpleScalarExpression`, `SimpleVectorExpression` | Stored in `DomainBase` and covered by `StorageType<Expression>`. They are model objects. |
| Friend functions and operators | `ConstantMass`, `ConstantDamping`, `ConstantStiffness`, `ConstantGeometry`, `set_load_multiplier`, `set_constraint_multiplier`, `get_domain`, `get_current_domain`, domain accessors, `MetaMat` operators | Must stay in the namespace of the class that befriends them. Since the classes stay global, these stay global. |

The project will still have many global names. That is an accepted trade-off:
model names are the public vocabulary, and the primary goal is to separate
reusable utilities from that vocabulary, not to eliminate every global name.

### 2.2 What moves under `suanpan`

| Kind | Examples | Reason |
| --- | --- | --- |
| Existing utility namespaces | `tensor`, `transform`, `shape`, `interpolation`, `area`, `hdf5`, `external_module` | Already namespaced, but not rooted at `suanpan`. |
| Numerical algorithms | `brent`, `ridders`, `homotopy_*`, `LBFGS`, `Quaternion` | Standalone algorithms/Math types, not model objects. |
| Signal/dynamics helpers | `resampling`, `WindowType`, `Oscillator`, `response_spectrum`, `sdof_response` | Standalone utility families. |
| I/O helpers | `save_result`, `save_gnuplot` | Standalone output helpers. |
| Parallel helpers | `thread_pool` | Standalone concurrency utility. |
| Eigensolvers | `eig_solve`, `feast_solve` | Standalone numerical entry points that operate on the global `MetaMat`/`Factory` types. |
| CLI and command layer | `argument_parser`, `process_command`, `process_file`, ... | Service layer, not model vocabulary. |
| Parser entry points | `create_new_element`, `create_new_material`, ... | Free functions that create model objects. Grouping them avoids creating a namespace per model class. |
| Tester entry points | `test_material*`, `test_section*` | Same as parser entry points. |
| Input/string helpers | `get_input`, `get_optional_input`, `is_equal`, `is_true`, `perturb`, ... | Already mixed between `suanpan` and the global namespace; unify under `suanpan`. |
| Filesystem alias | `fs` | Global namespace alias; move inside `suanpan`. |

### 2.3 Why this split works

* The model layer keeps its short names, so external modules and tests continue
  to compile against `Element`, `Material`, `Section`, `Solver`, `Step`, etc.
* The utility layer gets a single root, so `tensor::` no longer competes with
  third-party code and `suanpan::math::brent` has an obvious home.
* The difficult template and ADL cases disappear from the critical path:
  `MetaMat`, `Factory`, `Storage`, `DomainBase` and all friend functions stay
  global with their current declarations.
* No external-module ABI break is introduced: `SUANPAN_EXPORT` creator functions
  still return `unique_ptr<Element>`, `unique_ptr<Material>`, etc., with the same
  global types.

---

## 3. Current state

### 3.1 Inventory

| Metric | Current value |
| --- | --- |
| First-party files under `Constraint`, `Converger`, `Database`, `Domain`, `Element`, `Load`, `Material`, `Recorder`, `Section`, `Solver`, `Step`, `Toolbox`, `UnitTest`, `Developer` | 973 |
| Files containing a namespace declaration | 51 |
| Namespace blocks | 75 |
| Anonymous namespace blocks | 35 |
| Distinct top-level class/struct/enum names | ~697 |
| Top-level `using namespace arma;` | `suanPan.h:206` |
| Global `namespace fs = std::filesystem;` | `suanPan.h:209` |
| Existing first-party named namespaces | `suanpan`, `suanpan::test`, `suanpan::test::cdpm2`, `suanpan::expression`, plus the global namespaces `tensor`, `transform`, `shape`, `interpolation`, `area`, `hdf5`, `external_module` (`suanpan::graph` is a struct template, not a namespace) |
| Third-party namespaces (do not change) | `arma`, `Catch`, `tbb`, `mpl`, `fmt`, vendored solver code under `Toolbox/*-src`, `Toolbox/fext`, `Toolbox/tree` |

### 3.2 Existing utility namespaces

| Namespace | Qualified uses | Current location | Comment |
| --- | ---: | --- | --- |
| `tensor` | 334 | `Toolbox/tensor.h` | Contains `tensor::stress`, `tensor::strain`, `tensor::base`. |
| `transform` | 90 | `Toolbox/tensor.h` | Contains `transform::stress`, `transform::strain`, `transform::beam`, `transform::triangle`. |
| `shape` | 120 | `Toolbox/shape.h` | Contains `shape::plate`. |
| `interpolation` | 127 | `Toolbox/shape.h` | Linear/quadratic/cubic interpolation bases. |
| `area` | 20 | `Toolbox/shape.h` | `triangle`, `shoelace`; name is too generic. |
| `hdf5` | 19 | `Toolbox/HDF5Wrapper.h/.cpp` | Wrapper around HDF5; should not compete with third-party HDF5 names. |
| `external_module` | 6 | `Domain/ExternalModule.h` | One template function, `object`. |
| `suanpan::expression` | 7 | `Toolbox/utility.h` | Only `split`; the `Expression` classes are global. |

### 3.3 Global utility functions

The following function families are currently global and are the main remaining
source of accidental visibility:

* input helpers in `Toolbox/utility.h`: `get_input`, `get_optional_input`,
  `get_remaining`, `get_remaining_as_set`, `get_remaining_as_tuple`,
  `ignore_whitespace`, `is_equal`, `is_equal_any`, `if_startswith`,
  `if_contain`, `is_true`, `is_false`, `is_integer`, `perturb`;
* eigen solvers in `Toolbox/eigen_*.{h,cpp}`: `eig_solve`, `feast_solve`;
* math helpers: `brent`, `ridders`, `ridders_guess`, `homotopy_config`,
  `homotopy_solve`, `LBFGS`, `Quaternion`;
* signal/dynamics helpers: `WindowType`, `gcd`, window functions, `fir_*`,
  `upsampling`, `Oscillator`, `response_spectrum`, `sdof_response`;
* I/O helpers: `save_result`, `save_gnuplot`;
* CLI and parser entry points: `argument_parser`, `process_command`,
  `process_file`, all `create_new_*`, `test_material*`, `test_section*`;
* the `fs` namespace alias.

Moving these functions is low risk because they are not model types, do not take
part in the `StorageType<T>` specialisations and are not part of the external
module ABI.

### 3.4 What is not a problem

The following are **not** addressed by this plan:

* the global model class names themselves;
* the `using namespace arma;` directive;
* class renames;
* file moves;
* the design of `DomainBase`, `Storage`, `Factory` or `MetaMat`.

`using namespace arma;` remains a separate namespace-hygiene task. It is used by
essentially every file and must not be mixed into this restructuring.

---

## 4. Target design

### 4.1 Rules

1. **Model classes stay global.** Do not create `suanpan::element`,
   `suanpan::material`, `suanpan::section`, `suanpan::solver`,
   `suanpan::step`, `suanpan::constraint`, `suanpan::load`, `suanpan::recorder`
   or equivalents.
2. **Utilities live under `suanpan`.** A first-party utility namespace must be
   `suanpan` or a child of `suanpan`.
3. **At most three levels.** `suanpan::utility` or
   `suanpan::utility::subfamily`; never deeper.
4. **Two levels by default.** Use a third level only when the subfamily has its
   own base class or a genuinely separate set of entry points.
5. **Short names.** Prefer `suanpan::math`, `suanpan::tensor`,
   `suanpan::resampling`, `suanpan::cli`. Avoid invented abbreviations.
6. **Move whole utility families.** Move a function family, its helper types and
   its template specialisations in one commit.
7. **No `using namespace` in headers.** This is already a project rule in
   `CONTRIBUTING.md`. Local `using` declarations are allowed in `.cpp` files and
   tests.
8. **Anonymous namespaces stay anonymous.** Internal parser helpers keep
   internal linkage. Only public entry points move.
9. **Temporary aliases are allowed during migration.** They must be removed
   before the work is complete.
10. **Do not change model APIs.** `Element`, `Material`, `Section`, `Solver`,
    `Step`, `Constraint`, `Load`, `Recorder` and their constructors keep the same
    spelling.

### 4.2 Target namespace tree

```text
Global namespace (deliberately unchanged)
├── DomainBase, Domain, Node, Bead, Group, ConditionalModifier,
│   ExternalModule, Statistics
├── Element, ElementBase, ElementTemplate, Distributed, MappingDOF,
│   MaterialElement, SectionElement, DataElement, all concrete elements
├── Orientation, Patch, MaterialPatch*, SectionPatch*, vtkBase
├── Material, MaterialType, MaterialTester, all concrete materials
├── Section, SectionType, Fibre, SectionTester, all concrete sections
├── Constraint, BC, MPC, Criterion, Interaction, all concrete constraints
├── Load, Amplitude, all concrete loads/amplitudes
├── Recorder, OutputType, all recorders
├── Solver, Integrator, all solvers/integrators
├── Step, Converger, Modifier, Database
├── Factory, MetaMat, DenseMat, SparseMat, sparse forms,
│   SolverType, AnalysisType, StorageScheme, Precision
├── Tag, Storage, StorageType, ResourceHolder, TokenRegistry
├── IntegrationPlan, Expression, SimpleScalarExpression, SimpleVectorExpression
└── friend functions and operators of the model classes

suanpan
├── (existing helpers: to_upper/to_lower, approx_equal, clamp, unique,
│    parallel_invoke, for_each, max_element, hacker, sign, binomial, ...)
├── (input helpers: get_input, get_optional_input, get_remaining,
│    is_equal, is_equal_any, if_startswith, if_contain, is_true,
│    is_false, is_integer, perturb, ignore_whitespace)
├── fs
├── tensor          tensor helpers; stress; strain; base
├── transform       transformation helpers; stress; strain; beam; triangle
├── shape           shape-function matrices; plate
├── interpolation   linear/quadratic/cubic interpolation bases
├── geometry        triangle area, shoelace (replaces `area`)
├── resampling      WindowType, window functions, FIR filters, upsampling
├── math            Quaternion, brent, ridders, homotopy, LBFGS
├── dynamics        Oscillator, response_spectrum, sdof_response
├── concurrency     thread_pool
├── io              save_result, save_gnuplot
├── hdf5            HDF5 wrapper types
├── eigen           eig_solve, feast_solve
├── external        object (replaces `external_module`)
├── parser          create_new_* entry points
├── tester          test_material*, test_section* entry points
├── visualisation   vtkInfo, vtk_parser, vtk_cell_plot (optional; vtkBase stays global)
├── cli             argument_parser, process_command, process_file, ...
├── expression      split (only; the Expression classes stay global)
└── test            unit-test helpers; test::cdpm2
```

The heavy math namespaces remain short at the call site:

```cpp
suanpan::tensor::stress::invariant1(S);
suanpan::transform::strain::rotate(e, R);
suanpan::shape::quad(int_pts, order);
suanpan::interpolation::linear(X, Y);
suanpan::geometry::triangle(EC);
suanpan::math::ridders_guess(f, x1, x2, tol);
suanpan::resampling::fir_low_pass<suanpan::resampling::WindowType::Hamming>(8, .4);
suanpan::eigen::eig_solve(...);
suanpan::cli::process_command(model, line);
suanpan::parser::create_new_element(domain, command);
```

Model call sites are unchanged:

```cpp
auto element = std::make_shared<B21>(tag, node_tags, material_tag, section_tag);
auto material = std::make_shared<Elastic1D>(tag, elastic_modulus);
auto step = std::make_shared<Static>(tag);
auto solver = std::make_shared<Newton>(tag);
```

### 4.3 Mapping: existing namespaces

| Current namespace | Target | Migration aid |
| --- | --- | --- |
| `tensor` | `suanpan::tensor` | local alias in consuming `.cpp`; no global alias |
| `transform` | `suanpan::transform` | local alias in consuming `.cpp`; no global alias |
| `shape` | `suanpan::shape` | local alias in consuming `.cpp`; no global alias |
| `interpolation` | `suanpan::interpolation` | local alias in consuming `.cpp`; no global alias |
| `area` | `suanpan::geometry` | local alias `namespace area = suanpan::geometry;` in consuming `.cpp` |
| `hdf5` | `suanpan::hdf5` | local alias in consuming `.cpp`; headers use the qualified name |
| `external_module` | `suanpan::external` | update the 6 parser call sites; optional temporary alias |
| `suanpan::expression` | keep | only `split`; the `Expression` classes stay global |
| `suanpan::test`, `suanpan::test::cdpm2` | keep | already correctly nested |
| `suanpan::graph` (struct) | keep | already in `suanpan` |
| `suanpan::detail::magma` | keep | third-party detail namespace |
| anonymous parser namespaces | keep | internal linkage is correct |

### 4.4 Mapping: utility functions and files

| Current location | Names | Target |
| --- | --- | --- |
| `Toolbox/utility.h` | `get_input`, `get_optional_input`, `get_remaining`, `get_remaining_as_set`, `get_remaining_as_tuple`, `ignore_whitespace`, `is_equal`, `is_equal_any`, `if_startswith`, `if_contain`, `is_true`, `is_false`, `is_integer`, `perturb` | `suanpan` |
| `Toolbox/resampling.h/.cpp` | `WindowType`, `gcd`, `hamming`, `hann`, `blackman`, `blackman_nuttall`, `blackman_harris`, `flat_top`, all `fir_*`, `upsampling` | `suanpan::resampling` |
| `Toolbox/brent.hpp` | `brent` | `suanpan::math` |
| `Toolbox/ridders.hpp` | `ridders`, `ridders_guess` | `suanpan::math` |
| `Toolbox/homotopy.hpp` | `homotopy_config`, `homotopy_solve` | `suanpan::math` |
| `Toolbox/LBFGS.hpp` | `LBFGS` | `suanpan::math` |
| `Toolbox/Quaternion.hpp` | `Quaternion` | `suanpan::math` |
| `Toolbox/response_spectrum.h` | `Oscillator`, `response_spectrum`, `sdof_response` | `suanpan::dynamics` |
| `Toolbox/thread_pool.hpp` | `thread_pool` | `suanpan::concurrency` |
| `Toolbox/misc.h/.cpp` | `save_result`, `save_gnuplot` | `suanpan::io` |
| `Toolbox/eigen_arpack.*`, `eigen_feast.*`, `eigen_parpack.*`, `eigen_pfeast.*` | `eig_solve`, `feast_solve` | `suanpan::eigen` |
| `Toolbox/argument.h/.cpp` | `argument_parser`, `print_version`, `cli_mode`, `test_mode` | `suanpan::cli` |
| `Toolbox/command.h/.cpp` | `process_command`, `normalise_command`, `process_file`, `execute_command`, `get_history_path` | `suanpan::cli` |
| `Element/ElementParser.h/.cpp` | `create_new_element`, `create_new_mass`, `create_new_modifier`, `create_new_orientation` | `suanpan::parser` |
| `Material/MaterialParser.h/.cpp` | `create_new_material` | `suanpan::parser` |
| `Section/SectionParser.h/.cpp` | `create_new_section` | `suanpan::parser` |
| `Constraint/ConstraintParser.h/.cpp` | `create_new_constraint`, `create_new_criterion`, `create_new_interaction` | `suanpan::parser` |
| `Load/LoadParser.h/.cpp` | `create_new_load`, `create_new_amplitude` | `suanpan::parser` |
| `Recorder/RecorderParser.h/.cpp` | `create_new_recorder` | `suanpan::parser` |
| `Solver/SolverParser.h/.cpp` | `create_new_solver`, `create_new_integrator` | `suanpan::parser` |
| `Step/StepParser.h/.cpp` | `create_new_step` | `suanpan::parser` |
| `Converger/ConvergerParser.h/.cpp` | `create_new_converger` | `suanpan::parser` |
| `Domain/Group/GroupParser.h/.cpp` | `create_new_group` | `suanpan::parser` |
| `Toolbox/ExpressionParser.h/.cpp` | `create_new_expression` | `suanpan::parser` |
| `Material/MaterialTester.h/.cpp` | `test_material`, `test_material_with_base3d`, `test_material_by_load`, `test_material_by_load_with_base3d`, `test_material_by_strain_history`, `test_material_by_stress_history` | `suanpan::tester` |
| `Section/SectionTester.h/.cpp` | `test_section`, `test_section_by_deformation_history` | `suanpan::tester` |
| `Element/Visualisation/vtkParser.h/.cpp` | `vtkInfo`, `vtk_parser`, `vtk_cell_plot` | `suanpan::visualisation` (optional) |
| `Element/Visualisation/vtkBase.h` | `vtkBase` | keep global (base class of `ElementBase`) |
| `suanPan.h` | `fs` | `suanpan::fs` |

### 4.5 What deliberately stays global

| Item | Why |
| --- | --- |
| `IntegrationPlan` | Used unqualified in 59 element files; shared numerical vocabulary. Moving it would add `using` lines to most element sources without improving ownership. |
| `OutputType`, `to_category`, `to_index` | Used in 233 files across elements, materials, sections and recorders. Shared model vocabulary. |
| `TokenRegistry` | Generic registry used by both object parsers and the command dispatcher. |
| `ResourceHolder` | Base class of 38 model headers. |
| `Tag`, `CopyableTag`, `UniqueTag` | Base classes of every model object. |
| `Storage`, `StorageType` | Type-erased registries whose specialisations name every model type. Keeping them global preserves the current specialisation structure. |
| `Factory`, `MetaMat`, `DenseMat`, `SparseMat`, sparse forms | Operator overloads and ADL. Moving them would also require moving every operator and `to_mat`/`to_triplet_form` helper. |
| `Expression`, `SimpleScalarExpression`, `SimpleVectorExpression` | Stored in `DomainBase` and covered by `StorageType<Expression>`. |
| `suanpan::expression::split` | Already namespaced; it is a small string helper and does not imply moving the `Expression` classes. |

### 4.6 What is not allowed

* `suanpan::element`, `suanpan::material`, `suanpan::section`,
  `suanpan::constraint`, `suanpan::load`, `suanpan::recorder`,
  `suanpan::solver`, `suanpan::step`, `suanpan::converger`,
  `suanpan::modifier`, `suanpan::database`, `suanpan::domain`.
* `suanpan::model::...` wrappers around the model classes.
* A third level whose only purpose is to mirror a folder name
  (`suanpan::element::beam`, `suanpan::material::m3d`,
  `suanpan::section::s2d`).
* Permanent `using namespace` directives in public headers.
* Permanent global namespace aliases such as `namespace tensor = ...;`
  after the migration is complete.

---

## 5. Migration strategy

The migration is split into small, independently buildable phases. Each phase
must compile and pass the existing tests before the next phase starts. The order
moves the most self-contained utilities first and leaves the CLI/parser layer for
the end.

### Phase 0 — Baseline and guardrails

1. Branch from `dev`; keep the work in a dedicated branch.
2. Record a clean baseline:

   ```bash
   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=build/dist
   cmake --build build --target install --parallel
   ./build/dist/bin/suanPan -ct
   ```

   Optionally run `Script/Coverage.sh build` from inside the build directory to
   establish the end-to-end baseline.
3. Add this file and a short pointer in `CONTRIBUTING.md`.
4. Do not add the namespace checker yet. Add it after the first phase proves the
   target shape.

### Phase 1 — Nest the existing bare namespaces (easy, mechanical)

This is the highest-value, lowest-risk change because these namespaces already
exist and most call sites are already qualified.

1. `Toolbox/tensor.h`
   * Move `namespace tensor { ... }` and `namespace transform { ... }` inside
     `namespace suanpan { ... }`.
   * Keep `suanpan::tensor::stress`, `suanpan::tensor::strain`,
     `suanpan::tensor::base`, `suanpan::transform::stress`,
     `suanpan::transform::strain`, `suanpan::transform::beam` and
     `suanpan::transform::triangle` as nested namespaces.
   * Add temporary aliases at the end of the header:

     ```cpp
     namespace tensor = suanpan::tensor;
     namespace transform = suanpan::transform;
     ```

   * The existing `namespace suanpan { ramp(...) }` block can stay where it is.

2. `Toolbox/shape.h`
   * Move `interpolation` to `suanpan::interpolation`.
   * Rename `area` to `suanpan::geometry` and move the out-of-namespace
     template definitions (`area::triangle`, `area::shoelace`) inside the new
     `suanpan::geometry` block.
   * Move `shape` to `suanpan::shape`, keeping `shape::plate`.
   * Add temporary aliases:

     ```cpp
     namespace interpolation = suanpan::interpolation;
     namespace area = suanpan::geometry;
     namespace shape = suanpan::shape;
     ```

3. `Toolbox/HDF5Wrapper.h/.cpp`
   * Move `namespace hdf5` to `suanpan::hdf5`.
   * Add a temporary global alias in the header.

4. `Domain/ExternalModule.h`
   * Rename `namespace external_module` to `suanpan::external`.
   * Update the six parser call sites from `external_module::object(...)` to
     `suanpan::external::object(...)`.
   * No temporary alias is needed; the call-site count is small.

5. Build and run the tests. The expected diff is mostly namespace openings and
   closings plus the six external-module call sites. No model class changes.

### Phase 2 — Move self-contained utility families

Each item is a separate commit. Move the header and the implementation together.
Add local `using` declarations in the files that call the moved names.

1. `Toolbox/resampling.h/.cpp` → `suanpan::resampling`
   * Move `WindowType`, `gcd`, all window functions, all `fir_*` templates and
     explicit specialisations, and `upsampling`.
   * Update `Load/LoadParser.cpp`, `Load/Amplitude/Tabular.cpp`,
     `Load/Amplitude/NZStrongMotion.cpp`, `Toolbox/command.cpp` and
     `UnitTest/TestSampling.cpp`.
   * Keep the template specialisations in the same namespace as `WindowType`.

2. `Toolbox/brent.hpp`, `ridders.hpp`, `homotopy.hpp`, `LBFGS.hpp` →
   `suanpan::math`
   * Update `Material/Material1D/Hysteresis/SteelBRB.cpp`,
     `Material/Material1D/Hysteresis/BoucWen.cpp`,
     `Material/Material3D/Concrete/NonlinearCDP.cpp`,
     `Material/Material3D/Concrete/CDPM2.cpp`,
     `Material/Material3D/Orthotropic/NonlinearOrthotropic.cpp`,
     `UnitTest/TestRootFinding.cpp`, `UnitTest/TestHomotopy.cpp` and
     `UnitTest/TestSolver.cpp`.

3. `Toolbox/Quaternion.hpp` → `suanpan::math::Quaternion`
   * Move the forward declaration in `Toolbox/tensor.h` inside
     `namespace suanpan::math`.
   * Update `suanpan::transform::to_quaternion` to return
     `math::Quaternion<T>`.
   * Update `Material/Material3D/Wrapper/Rotation3D.cpp` and
     `UnitTest/TestQuaternion.cpp`.

4. `Toolbox/response_spectrum.h` → `suanpan::dynamics`
   * Update `Toolbox/command.cpp`.

5. `Toolbox/thread_pool.hpp` → `suanpan::concurrency`.

6. `Toolbox/misc.h/.cpp` → `suanpan::io`
   * Update `Material/MaterialTester.cpp`, `Section/SectionTester.cpp` and
     `Toolbox/command.cpp`.

7. `Toolbox/eigen_arpack.*`, `eigen_feast.*`, `eigen_parpack.*`,
   `eigen_pfeast.*` → `suanpan::eigen`
   * Move `eig_solve` and `feast_solve` declarations and definitions together.
   * Update `Solver/Arnoldi.cpp`, `Solver/FEAST.cpp`,
     `Solver/Integrator/Implicit/WilsonPenzienNewmark.cpp`,
     `Step/Buckle.cpp` and `UnitTest/TestEigen.cpp`.

8. Optional: `Element/Visualisation/vtkParser.h/.cpp` →
   `suanpan::visualisation`
   * Move `vtkInfo`, `vtk_parser`, `vtk_cell_plot`.
   * Leave `vtkBase` global because it is a base class of `ElementBase`.
   * Update `Recorder/VisualisationRecorder.*` and `Toolbox/command.cpp`.
   * This is optional because VTK support is build-flag dependent. If it is
     included, do it as a separate commit.

After each item, build and run the tests. If a template specialisation cannot be
found, the fix is to move it with its primary template, not to add a global
`using namespace`.

### Phase 3 — Foundation helpers and CLI

1. Move the input/string helpers from the global part of `Toolbox/utility.h`
   into `suanpan`:
   * `get_input`, `get_optional_input`, `get_remaining`,
     `get_remaining_as_set`, `get_remaining_as_tuple`, `ignore_whitespace`,
     `is_equal`, `is_equal_any`, `if_startswith`, `if_contain`, `is_true`,
     `is_false`, `is_integer`, `perturb`.
   * Add local `using` declarations in the `.cpp` files that use them. Do not add
     a global `using` block to the header.
   * Update `Toolbox/utility.cpp` definitions to `suanpan::...` or wrap them in
     the namespace.

2. Move `namespace fs = std::filesystem;` from global scope in `suanPan.h` into
   `suanpan`:
   ```cpp
   namespace suanpan {
   namespace fs = std::filesystem;
   }
   ```
   * Update the 15 files that use `fs::`.
   * `Toolbox/command.h` will resolve `fs::path` through `suanpan::cli` →
     `suanpan` once the CLI move below is done.

3. Move `Toolbox/argument.h/.cpp` and `Toolbox/command.h/.cpp` into
   `suanpan::cli`:
   * `argument_parser`, `print_version`, `cli_mode`, `test_mode`;
   * `process_command`, `normalise_command`, `process_file`,
     `execute_command`, `get_history_path`.
   * Keep the large anonymous namespace in `command.cpp` where it is. Only the
     public definitions at the end need to be inside `namespace suanpan::cli`.
   * Update `suanPan.cpp` to call `suanpan::cli::argument_parser`.
   * Update `UnitTest/TestMode.cpp` to define `suanpan::cli::test_mode`.

4. Build and run the tests.

### Phase 4 — Parser and tester entry points

The parser factories are free functions, not model classes, and they are only
called from `Toolbox/command.cpp`. Grouping them avoids creating a namespace per
model class.

1. For each `*Parser.h`, wrap the public `create_new_*` declarations in
   `namespace suanpan::parser { ... }`.
2. For each `*Parser.cpp`, move the public definitions into
   `namespace suanpan::parser { ... }`.
   * The internal `new_*` helpers and the `TokenRegistry` table stay in the
     anonymous namespace. Unqualified lookup from the public function still
     finds them through the enclosing global namespace.
   * Do not move `TokenRegistry` itself.
3. Move `test_material*` and `test_section*` from `Material/MaterialTester.*`
   and `Section/SectionTester.*` into `namespace suanpan::tester`.
4. Update `Toolbox/command.cpp` with local `using` declarations, for example:

   ```cpp
   using suanpan::parser::create_new_element;
   using suanpan::parser::create_new_material;
   using suanpan::parser::create_new_section;
   using suanpan::tester::test_material;
   using suanpan::tester::test_section;
   ```

   Alternatively, qualify the calls in the command table. Do not add a global
   `using namespace`.

5. Build and run the tests. `Toolbox/command.cpp` is the best checklist: every
   parser entry it calls should now be qualified.

### Phase 5 — Cleanup and verification

1. Remove every temporary namespace alias:
   `tensor`, `transform`, `shape`, `interpolation`, `area`, `hdf5`.
2. Update call sites that relied on the aliases:
   * In `.cpp` files with many uses, add a local
     `namespace tensor = suanpan::tensor;` (and the same for `transform`,
     `shape`, `interpolation`, `geometry`) at the top of the file.
   * In headers and in files with only a few uses, use the fully qualified
     `suanpan::...` name.
   * Do not leave a permanent global alias in a public header.
3. Update tests to use canonical names:
   * `UnitTest/TestTensor.cpp`: `using namespace suanpan::tensor;`.
   * `UnitTest/TestSampling.cpp`: `using namespace suanpan::resampling;` or
     explicit `using` declarations.
   * `UnitTest/TestRootFinding.cpp`: `using namespace suanpan::math;`.
   * `UnitTest/TestHomotopy.cpp`: `using namespace suanpan::math;`.
   * `UnitTest/TestQuaternion.cpp`: `using suanpan::math::Quaternion;`.
   * `UnitTest/TestSolver.cpp`: `using suanpan::math::LBFGS;`.
   * `UnitTest/TestEigen.cpp`: `using suanpan::eigen::eig_solve;`.
   * `UnitTest/TestMode.cpp`: `suanpan::cli::test_mode`.
4. Update `Developer/` examples only if they use moved utility names. Model
   types are unchanged, so the external-module ABI and source compatibility are
   preserved.
5. Add `Script/NamespaceCheck.sh` and enable it in CI (done: the
   `check-namespaces` job in `build-develop.yml`).
6. Run the full end-to-end checks:
   ```bash
   ./build/dist/bin/suanPan -ct
   cd build
   ../Script/Coverage.sh .
   ```
   Also build with `SP_BUILD_DLL_EXAMPLE=ON` and run an example that uses
   `import`.

---

## 6. Handling the difficult cases

The risky cases are now much smaller than in the previous draft. The model
classes do not move, so their template specialisations, friend functions, ADL
and external ABI are untouched.

### 6.1 ADL and qualified calls in `tensor`, `transform`, `shape`

These namespaces contain free functions taking Armadillo types. Armadillo's
associated namespace is `arma`, so ADL will not find `suanpan::tensor::*` for an
unqualified call. The current code already writes `tensor::...` in almost every
place, so the move is safe.

* During migration, the temporary global aliases keep the existing qualified
  calls working.
* After cleanup, `.cpp` files can use a local
  `namespace tensor = suanpan::tensor;` to keep the source short. This is a
  local, file-scope alias, not a header-level `using namespace`.
* Headers should use the fully qualified `suanpan::tensor::...` name.

### 6.2 `Quaternion` forward declaration

`Toolbox/tensor.h` currently forward-declares `template<typename T> class
Quaternion;` at global scope and `transform::to_quaternion` returns
`Quaternion<T>`. When `Quaternion` moves to `suanpan::math`:

* move the forward declaration into `namespace suanpan::math`;
* return `math::Quaternion<T>` from `suanpan::transform::to_quaternion`;
* update `Toolbox/Quaternion.hpp` to define the class in `suanpan::math`;
* update the two call sites (`Material/Material3D/Wrapper/Rotation3D.cpp` and
  `UnitTest/TestQuaternion.cpp`).

### 6.3 Resampling template specialisations

`WindowType` and the `fir_*<WindowType::...>` explicit specialisations must live
in the same namespace. Move the enum, the primary templates, the specialisations
and `upsampling` together. If an explicit specialisation is left at global
scope, the compiler will either reject it or instantiate the primary template
and throw `std::invalid_argument` at runtime.

### 6.4 Parser factories and anonymous namespaces

The public parser functions are currently global by accident. The internal
`new_*` helpers are in anonymous namespaces and should stay there. The target
structure is:

```cpp
namespace suanpan::parser {
namespace {
void new_b21(...) { /* internal */ }
}

int create_new_element(...) { /* public */ }
}
```

If wrapping the whole `.cpp` produces too large a diff, wrap only the public
definitions. The anonymous helpers remain reachable through the enclosing global
namespace. Do not move the anonymous namespace to a public namespace.

### 6.5 `command.cpp` and the command dispatcher

`Toolbox/command.cpp` contains a large anonymous namespace (`cmd_context`,
handler lambdas, command table) and a small number of public definitions at the
end. Move only the public definitions into `suanpan::cli`. The anonymous
namespace can remain at global scope and is still reachable by unqualified
lookup from inside `suanpan::cli`.

Add local `using` declarations for the parser/tester entry points and for
`get_input`/`is_equal` if needed. Do not add a global `using namespace suanpan`.

### 6.6 `using namespace arma`

`using namespace arma;` remains global and is out of scope. It is used by
essentially every file; removing it would turn this restructuring into an
unreadable diff. It should be handled later as a separate change, after this
plan is complete.

### 6.7 External modules

`SUANPAN_EXPORT` creator functions still return `unique_ptr<Element>`,
`unique_ptr<Material>`, `unique_ptr<Section>`, etc., with the same global types.
Therefore:

* the external-module ABI does not change;
* existing external modules do not need to be recompiled for model types;
* if an external module uses `tensor::`, `transform::`, `shape::` or `hdf5::`,
  the temporary aliases keep it working during migration;
* update `Developer/` examples only if they use moved utility names.

### 6.8 Tests

Tests are internal and should use canonical names. Prefer a small number of
explicit `using` declarations at the top of each test file. `using namespace` is
acceptable in a `.cpp` test file, but avoid it in test headers.

`TestCDPM2.cpp` already uses `suanpan::test::cdpm2`; that pattern is correct and
can stay.

---

## 7. Verification and definition of done

### 7.1 Per-phase checks

After every phase:

1. Configure and build:
   ```bash
   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=build/dist
   cmake --build build --target install --parallel
   ```
2. Run the full unit suite:
   ```bash
   ./build/dist/bin/suanPan -ct
   ```
3. Run the relevant tag subset for the module that moved, for example:
   ```bash
   ./build/dist/bin/suanPan -ct "[Utility][Utility.Matrix]"
   ```
4. Before merging a phase, run the end-to-end coverage script:
   ```bash
   cd build
   ../Script/Coverage.sh .
   ```

### 7.2 Final definition of done

* Every first-party utility namespace is `suanpan` or a child of `suanpan`.
* No bare global namespace remains: `tensor`, `transform`, `shape`,
  `interpolation`, `area`, `hdf5` and `external_module` are gone.
* No first-party utility free function remains at global scope:
  * no global `get_input` family;
  * no global `brent`, `ridders`, `homotopy_*`, `LBFGS`, `Quaternion`;
  * no global `eig_solve`, `feast_solve`;
  * no global `save_result`, `save_gnuplot`;
  * no global `WindowType`, `fir_*`, `upsampling`;
  * no global `argument_parser`, `process_command`, `process_file`,
    `create_new_*`, `test_material*`, `test_section*`.
* Model friend functions and operators (`ConstantMass`, `set_load_multiplier`,
  `MetaMat` operators, domain accessors, ...) stay global with their classes.
* Model classes remain global and keep their current names.
* No namespace nesting exceeds three levels.
* No first-party header contains `using namespace ...;`.
* No temporary global namespace alias remains.
* `./build/dist/bin/suanPan -ct` passes.
* `Script/Coverage.sh build` passes.
* `SP_BUILD_DLL_EXAMPLE=ON` builds, and the `import` example still loads the
  developer module.
* `Developer/` examples compile with the new utility names if they use them.
* `CHANGELOG.md` documents the utility namespace changes for external module
  authors.

### 7.3 Suggested namespace checker

Add `Script/NamespaceCheck.sh` that scans first-party files and fails on:

1. a first-party namespace definition whose name is not `suanpan` and does not
   start with `suanpan::`;
2. namespace nesting deeper than three levels;
3. `using namespace` in a first-party `.h`/`.hpp` file.

The checker should ignore anonymous namespaces and namespace aliases such as
`namespace fs = std::filesystem;`. It must **not** fail on global `class`,
`struct` or `enum` declarations. Model classes are intentionally global in this
plan.

The checker can be simple text-based and independent of the build system so it
can run in the existing CI `guard` job. Exclude `Include/`, `Libs/`, vendored
`Toolbox/*-src`, `Toolbox/fext`, `Toolbox/tree` and build directories.

---

## 8. Risks and mitigations

| Risk | Mitigation |
| --- | --- |
| Large diff in heavily used namespaces (`tensor`, `transform`, `shape`, `interpolation`) | Keep temporary global aliases during migration; after cleanup, add local namespace aliases in `.cpp` files instead of editing every line. |
| ADL breaks for Armadillo-dependent free functions | Calls are already qualified; use temporary aliases and local aliases rather than unqualified calls. |
| A `fir_*` explicit specialisation is left outside `suanpan::resampling` | Move enum, primary templates, specialisations and `upsampling` in one commit; test `TestSampling.cpp`. |
| `Quaternion` forward declaration is missed | Update `Toolbox/tensor.h` and `Toolbox/Quaternion.hpp` together; compile `Rotation3D.cpp` and `TestQuaternion.cpp`. |
| Parser helpers accidentally become external | Keep anonymous namespaces anonymous; move only public `create_new_*` definitions. |
| `command.cpp` accumulates global using declarations | Use local `using` declarations only; never add `using namespace suanpan` to a header. |
| External modules break | Model types do not move, so the ABI is unchanged; temporary aliases cover moved utilities during migration. |
| `using namespace arma` makes names ambiguous after nesting | Keep the Arma cleanup separate; do not add broad `using namespace suanpan::...` to headers. |
| Tests rely on old global utility names | Update tests explicitly; do not add permanent global aliases for test convenience. |

---

## 9. Recommended commit sequence

Use small, reviewable commits. Each commit must leave the tree buildable.

1. `docs: add revised namespace restructuring plan`
2. `refactor: nest tensor and transform under suanpan`
3. `refactor: nest shape, interpolation and geometry under suanpan`
4. `refactor: nest hdf5 and external module helpers under suanpan`
5. `refactor: move resampling and math helpers under suanpan`
6. `refactor: move dynamics, concurrency, io and eigen helpers under suanpan`
7. `refactor: move input helpers and fs alias into suanpan`
8. `refactor: move argument and command layer into suanpan::cli`
9. `refactor: move parser entry points into suanpan::parser`
10. `refactor: move tester entry points into suanpan::tester`
11. `refactor: remove temporary namespace aliases and update tests`
12. `build: add namespace checker`

Do not squash the whole migration into one commit. Reviewers need to see the
utility boundaries and the parser/CLI split separately.

---

## 10. Open decisions

These points were confirmed during implementation:

1. **`external_module` target.** Recommended: `suanpan::external` with
   `suanpan::external::object`. Alternative: rename the function to
   `suanpan::load_external_object` and avoid a namespace with only one function.
2. **`IntegrationPlan`.** Recommended: keep it global. Alternative:
   `suanpan::quadrature::IntegrationPlan` as a later, separate cleanup if the
   team wants all numerical utilities namespaced.
3. **`OutputType`.** Recommended: keep it global. Alternative: move it to
   `suanpan` as a shared vocabulary enum if the team wants it out of the global
   namespace; moving it into a recorder-specific namespace is not part of this
   plan because recorder classes stay global.
4. **`TokenRegistry` and `ResourceHolder`.** Recommended: keep them global as
   infrastructure. Alternative: move `TokenRegistry` to `suanpan` and
   `ResourceHolder` to `suanpan` as a separate small cleanup.
5. **`vtkInfo` / `vtk_parser` / `vtk_cell_plot`.** Recommended: move the VTK
   parser helpers to `suanpan::visualisation` only if VTK builds are part of the
   supported matrix; otherwise leave VTK untouched. `vtkBase` stays global in
   either case because it is a base class of `ElementBase`.
6. **Permanent short aliases.** Recommended: remove all temporary aliases and
   use local aliases in `.cpp` files. If the team prefers shorter global call
   sites, a permanent `namespace tensor = suanpan::tensor;` is possible, but it
   reintroduces a global name and is not recommended.

---

## 11. Implementation status

The migration has been implemented on `feature/namespace-cleanup`, rebased onto
`dev`. The commits follow the phase order:

| Commit | Phase | Scope |
| --- | --- | --- |
| `docs: add revised namespace restructuring plan` | 0 | this plan |
| `refactor: nest utility namespaces under suanpan` | 1 | `tensor`, `transform`, `shape`, `interpolation`, `area` → `geometry`, `hdf5`, `external` |
| `refactor: move resampling helpers into suanpan::resampling` | 2 | `WindowType`, filters, upsampling |
| `refactor: move numerical and quaternion helpers into suanpan::math` | 2 | `brent`, `ridders`, `homotopy`, `LBFGS`, `Quaternion` |
| `refactor: move dynamics, concurrency, io and eigen helpers under suanpan` | 2 | `response_spectrum`, `thread_pool`, `misc`, `eigen_*` |
| `refactor: move input helpers and filesystem alias into suanpan` | 3 | input/string helpers and `suanpan::fs` |
| `refactor: move CLI entry points into suanpan::cli` | 3 | `argument_*`, `command_*` |
| `refactor: move parser and tester entry points into suanpan namespaces` | 4 | `suanpan::parser`, `suanpan::tester` |
| `refactor: remove global namespace aliases and add namespace guard` | 5 | `Script/NamespaceCheck.sh`, alias removal, test updates |
| `style: apply clang-format to migrated sources` | 5 | clang-format 23 over the migrated files |
| `refactor: update developer examples for moved input helpers` | 5 | `using suanpan::get_input;` in `Developer/` |
| `docs: sync namespace plan with implementation` | 5 | this section |

Implementation notes:

* Nested namespaces use the C++17 form, for example
  `namespace suanpan::tensor { ... }`, not nested `namespace` blocks.
* Temporary global aliases (`tensor`, `transform`, `shape`, `interpolation`,
  `area`, `hdf5`) were used only during phases 1–4 and have been removed.
  Consuming `.cpp` files now contain local aliases such as
  `namespace tensor = suanpan::tensor;`, while headers use qualified names.
* `area` remains only as a local alias for `suanpan::geometry`; the namespace
  itself no longer exists.
* `hdf5` headers (`Database/HDF.h`, `Recorder/FrameRecorder.h`) use
  `suanpan::hdf5::File` directly.
* `suanpan::cli` and `suanpan::parser` are used from `Toolbox/command.cpp` and
  `suanPan.cpp` through explicit `using` declarations, not `using namespace`.
* `UnitTest/TestTensor.cpp`, `TestSampling.cpp`, `TestRootFinding.cpp`,
  `TestHomotopy.cpp`, `TestQuaternion.cpp`, `TestSolver.cpp`, `TestEigen.cpp`,
  `TestUtility.cpp` and `TestMode.cpp` use the canonical `suanpan::...` names.
* `Script/NamespaceCheck.sh` enforces the three guard rules from section 7.
  It ignores anonymous namespaces and namespace aliases and allows the
  out-of-scope `using namespace arma;` in `suanPan.h`.
* The optional `suanpan::visualisation` move for the VTK parser helpers was not
  applied because VTK builds are optional. `vtkBase` remains global.
* `Developer/` examples only needed `using suanpan::get_input;`; model types are
  unchanged, so the external module interface and source compatibility are
  preserved.
