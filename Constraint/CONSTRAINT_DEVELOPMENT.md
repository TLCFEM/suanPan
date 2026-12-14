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

# Developing a Constraint

This guideline is for developers who plan to add a new constraint to suanPan. It covers
the base class contract, the enforcement methods, when connectivity must be declared, and
the checks expected before opening a pull request.

## Contents

- [The constraint pipeline at a glance](#the-constraint-pipeline-at-a-glance)
- [Choose the enforcement method](#choose-the-enforcement-method)
- [Implementing each method](#implementing-each-method)
- [Connectivity and `is_connected`](#connectivity-and-is_connected)
- [Targets and DOF collection](#targets-and-dof-collection)
- [Lifecycle and state](#lifecycle-and-state)
- [Thread safety](#thread-safety)
- [Parser, build and example](#parser-build-and-example)
- [Tests](#tests)
- [Checklist](#checklist)
- [Common pitfalls](#common-pitfalls)
- [File map](#file-map)

## The constraint pipeline at a glance

`Constraint` (`Constraint/Constraint.h`) derives from `ConditionalModifier`
(`Domain/ConditionalModifier.h`). A constraint is parsed by `ConstraintParser.cpp`, stored in the
domain's constraint pool, and processed by the integrator. It can contribute to the system in
three places:

1. **Main matrix.** `Domain::assemble_constraint_stiffness()` (`Domain/Domain.cpp:1362`) assembles
   `get_stiffness()` at `get_node_dof()` into the factory stiffness. This path is what bandwidth
   and RCM reordering care about.
2. **Auxiliary (multiplier) block.** `Domain::process_constraint()` assigns multipliers and copies
   `get_auxiliary_stiffness()`, `get_auxiliary_resistance()` and `get_auxiliary_load()` into the
   auxiliary vectors and matrix (`Domain/Domain.cpp:1277-1295`). This block is appended after the
   main matrix.
3. **Direct modification.** A constraint may write into the factory matrices itself, for example
   `PenaltyBC`/`MultiplierBC` in `Constraint/BC.cpp`.

The storage scheme is selected by the step (`Step/Step.cpp:26-30`). Bandwidth is only meaningful for
banded storage (`BAND`, `BANDSYMM`); full, symmetric packed and sparse storage do not use it.

## Choose the enforcement method

| method | what you fill | where it is assembled | `is_connected` |
| --- | --- | --- | --- |
| Penalty / main stiffness | `stiffness` (`sp_mat`) indexed in `target_dof` order | `Domain::assemble_constraint_stiffness` | `true` only if off-diagonal **and** target-based |
| Lagrange multiplier | `set_multiplier_size`, `auxiliary_stiffness`, `auxiliary_resistance`, `auxiliary_load` | auxiliary block in `Domain::process_constraint` | `false`, unless the class also writes main stiffness |
| Direct global modification | factory matrices under their mutex | immediately in `process` | `false` for `unify`/`nullify`/diagonal writes |
| Mixed | both of the above | both | `true` if the main-matrix part couples DOFs |
| Particle / interaction | direct pair blocks, or interaction objects | direct writes in `process` | `false` (these models reject banded storage) |

## Implementing each method

### Common contract

Every new constraint needs:

- A header and source in `Constraint/`, with the GPL header used throughout the tree and the same
  include style as neighbouring headers.
- A constructor forwarding tag, amplitude tag, DOF order, DOF component and multiplier size to
  `Constraint`.
- `initialize()`: always call `Constraint::initialize(D)` first, then validate targets and cache
  DOFs.
- `process()` and, when resistance and stiffness are not produced together,
  `process_resistance()`. The default `ConditionalModifier::process_resistance` calls `process`.
- Status hooks: `update_status`, `commit_status`, `clear_status`, `reset_status`.
- `deinitialize()` if the constraint can be re-initialized with different data.
- Registration in `Constraint/ConstraintParser.cpp` and the source in
  `Constraint/CMakeLists.txt` (`target_sources` is explicit, never globbed).

A minimal penalty-style skeleton:

```cpp
class MyConstraint final : public Constraint {
public:
    MyConstraint(const unsigned T, const unsigned A, uvec&& N, const double K)
        : Constraint(T, A, suanpan::translational(3), {}, 0)
        , factor(K) {
        target_node = std::move(N);
    }

    int initialize(const shared_ptr<DomainBase>& D) override {
        if(SUANPAN_SUCCESS != Constraint::initialize(D)) return SUANPAN_FAIL;
        if(!validate_node(D)) return SUANPAN_FAIL;

        target_dof = collect_node_dof(D);
        if(target_dof.is_empty()) return SUANPAN_FAIL;

        return SUANPAN_SUCCESS;
    }

    int process(const shared_ptr<DomainBase>&) override {
        stiffness.zeros(target_dof.n_elem, target_dof.n_elem);
        // fill using positions in target_dof, not global DOF labels
        return SUANPAN_SUCCESS;
    }

    void commit_status() override {}
    void clear_status() override {}
    void reset_status() override {}

private:
    double factor;
};
```

### Penalty

- Set `target_dof` in `initialize()` (usually `collect_node_dof(D)`), or fill it manually when the
  constraint works on all nodes.
- The local `stiffness` is indexed by position in `target_dof`. A DOF ordering mismatch silently
  assembles stiffness on the wrong DOFs.
- Keep `lagrangian_size` at zero unless the method also uses multipliers.
- You do not need a factory mutex for the local `stiffness`: it is assembled by the domain after
  `process()` returns.
- In explicit analysis `process()` may be skipped; make sure `process_resistance()` still produces
  the force vector.
- If the local stiffness has off-diagonal entries, revisit
  [`is_connected`](#connectivity-and-is_connected).

### Lagrange multiplier

- Call `set_multiplier_size(n)` **before** filling `stiffness`/`resistance`: it resets both.
  `FixedLength` only requests a multiplier while its bound is active.
- Size `auxiliary_stiffness` as `W->get_size() x n`; fill `auxiliary_resistance` and
  `auxiliary_load` consistently.
- Implement `update_status(incre_lambda)`, `commit_status()`, `clear_status()` and
  `reset_status()` for `trial_lambda`/`current_lambda`.
- Multiplier DOFs are appended after the main matrix. They are not part of the RCM graph, and the
  main-matrix bandwidth does not describe the auxiliary block.
- A multiplier-only constraint does not couple main DOFs; leave `is_connected()` false.

### Direct global modification

- Acquire the corresponding factory mutex, for example
  `std::scoped_lock lock(W->get_stiffness_mutex());`, before writing a shared matrix.
- `unify(index)` is `nullify(index)` plus a unit diagonal entry, and `nullify` only zeroes existing
  entries. Neither creates off-diagonal coupling, so no connectivity flag is needed.
- If you add off-diagonal entries with `at(i, j)`, treat the constraint like a penalty one for
  connectivity purposes.

### Particle and interaction constraints

`ParticleCollision` and `MolecularDynamics` require `FULL`, `SPARSE` or `SPARSESYMM` storage
(`Constraint/ParticleCollision.cpp:27`, `Constraint/MolecularDynamics.h:68`). They never run with
banded storage, so their coupling cannot affect bandwidth and no connectivity flag is useful.
Interaction objects (`Hertzian`, `FixedParticle`, ...) are applied by `MolecularDynamics` and write
directly into the factory matrices.

### Mixed constraints

`FixedLength`, `NodeLine` and `NodeFacet` fill both a local `stiffness` and multiplier data. They are
the reference for how to combine the two methods, including the status hooks.

## Connectivity and `is_connected`

`is_connected()` (`Domain/ConditionalModifier.h:201`) tells `Domain::reorder_dof()`
(`Domain/Domain.cpp:870`) that the constraint behaves like an element for the RCM graph. For each
constraint returning true, `get_involving_dofs()` is inserted into the graph as **one clique**
(`Domain/Domain.cpp:894-897`). It is checked even for inactive constraints.

### Decision rules

Override `is_connected()` to return true only when **all** of the following hold:

- [ ] The constraint adds **off-diagonal** entries to the **main** matrix (stiffness, mass, damping,
      geometry or nonviscous), and those entries are not already implied by element connectivity.
- [ ] The involved DOFs are reachable from `target_node` or `target_element`, because
      `get_involving_nodes()` only looks at those two lists.
- [ ] Banded storage is possible for the models that use it. If the constraint requires full or
      sparse storage, the flag has no effect.

Leave it false when:

- [ ] The constraint only writes diagonal entries (`PenaltyBC`, `FixedParticle`).
- [ ] The constraint only writes the auxiliary block (`MultiplierBC`, `Embed`, `MPC`,
      `UniformDisplacement`, `RigidWallMultiplier`).
- [ ] The constraint is particle/interaction based and therefore restricted to full or sparse
      storage (`ParticleCollision*`, `MolecularDynamics*`).
- [ ] The class has no targets, so `get_involving_dofs()` would return nothing.

### Never return true without targets

`ConditionalModifier::get_involving_nodes()` (`Domain/ConditionalModifier.cpp:108`) is **not
virtual** and returns only `target_node` plus nodes of `target_element`. A class with empty targets
contributes no DOFs even if `is_connected()` is true.

Do not "fix" this by returning all nodes: `Domain::reorder_dof()` inserts the returned DOF set as a
single clique, so all nodes would become a complete graph and the ordering would be destroyed.
Pair-wise coupling must be expressed through actual targets, or through a new mechanism.

### Timing matters

`reorder_dof()` runs inside `Domain::initialize` (`Domain/Domain.cpp:1044`), before constraints are
initialized and processed. `target_dof` computed in `process()` is therefore too late for
`is_connected()`. Targets must be known from the model file at construction time.

During reordering, `Node::get_reordered_dof()` falls back to the original DOF labels, so
`get_involving_dofs()` sees the pre-reordering numbering, which is the same numbering used by the
element DOF encodings.

### Inheritance

`is_connected()` is inherited. If a base class returns true, every derived class must reconsider:

- `RigidWallMultiplier` derives from `RigidWallPenalty` but uses multipliers. If the penalty base
  ever flags connectivity, the multiplier class must override it back to false.
- `MinimumGap`, `MaximumGap` and `Sleeve` derive from `FixedLength` and correctly inherit `true`.

### Current classes

| class | main-matrix coupling | targets | `is_connected` | note |
| --- | --- | --- | --- | --- |
| `FixedLength`, `MinimumGap`, `MaximumGap`, `Sleeve` | yes | nodes | **true** | i-j stiffness blocks |
| `NodeLine`, `NodeFacet` | yes | nodes/elements | **true** | skew blocks between nodes |
| `PenaltyBC` | diagonal only | nodes | false | correct |
| `MultiplierBC` | none (`unify`/`nullify`) | nodes | false | correct |
| `Embed`, `MPC`, `UniformDisplacement` | auxiliary only | nodes/elements | false | correct for bandwidth |
| `RigidWallPenalty`, `RestitutionWallPenalty` | intra-node block | none | false | 1D block is diagonal; wall examples use non-banded storage |
| `ParticleCollision2D/3D`, `LJPotential2D`, `LinearSpring2D` | pair blocks | none | false | full/sparse storage only |
| `MolecularDynamics2D/3D` | pair blocks via interactions | none | false | full/sparse storage only |
| `RigidWallMultiplier` | auxiliary only | none | false | must stay false |

## Targets and DOF collection

- `target_node` and `target_element` (`uvec`) identify what the constraint applies to. An empty
  target has an asymmetric meaning: `validate_node()`/`validate_element()` treat it as "all
  nodes/elements" (`Domain/ConditionalModifier.cpp:27-55`), while `get_involving_nodes()` returns
  nothing.
- `dof_order` is the requested DOF ordering (for example `suanpan::translational(3)`),
  `dof_component` is the unordered set of DOFs. `get_dof_component()` returns `dof_component` when
  set, otherwise `dof_order`.
- `collect_node_dof()` returns an empty vector when no DOF component is specified
  (`Domain/ConditionalModifier.cpp:57-78`). Pass a DOF component if you want collected DOFs.
- Validate targets before using them: `validate_node(D)` and `validate_element(D)` check existence,
  activity and DOF compatibility.
- `Node::DOF` enumerates the available DOFs; helper factories such as `suanpan::translational()`
  and `suanpan::mechanical()` are in `Domain/Node.h`.

## Lifecycle and state

- `initialize()`: call the base first, validate, cache DOFs, set matrix sizes.
- `process()`: assemble stiffness/resistance for the current trial state.
- `process_resistance()`: resistance-only path used by explicit integrators and by
  `process_constraint_resistance()`.
- `update_status(lambda)`: consume the multiplier increment.
- `commit_status()`: accept the trial state.
- `clear_status()`: reset the trial state after a failed step.
- `reset_status()`: restore the committed state.
- `deinitialize()`: mark the object uninitialized so it can be re-initialized.
- Amplitude scaling comes from `get_amplitude(D)`; the base class sets its start time from the step
  pool.

## Thread safety

`Domain::process_constraint()` processes constraints in parallel (`Domain/Domain.cpp:1249-1264`).
Consequences:

- Keep mutable state per constraint object; do not share scratch buffers across objects.
- Lock the factory mutex when writing stiffness, mass, damping, geometry, nonviscous or the
  auxiliary matrices directly.
- Local `stiffness`/`auxiliary_*` members are consumed after `process()` returns and need no lock.
- Avoid holding a factory lock while acquiring another or while doing expensive work.

## Parser, build and example

1. Add a factory function in `Constraint/ConstraintParser.cpp` following the style of the
   neighbours (read the rest of the command stream, validate inputs, call `suanpan_error` on bad
   input).
2. Register the token and any aliases in the `TokenRegistry` in `create_new_constraint`. Matching is
   case-insensitive.
3. Add the `.cpp` to `target_sources` in `Constraint/CMakeLists.txt` and re-run CMake.
4. Add a small model under `Example/` (constraint examples conventionally live in
   `Example/Other/`) and verify it runs with
   `./build-mt/suanPan -nc -f Example/Other/MyConstraint.supan`.

## Tests

- Add a Catch2 test under `UnitTest/` (for example `TestConstraint.cpp`) and list it explicitly in
  `UnitTest/CMakeLists.txt`.
- Cover more than parsing: stiffness/resistance values, multiplier residuals, status lifecycle and
  the explicit `process_resistance` path.
- If you flag connectivity, add a test that would fail if the flag were wrong. A useful pattern is
  to build the model, reorder it and compare the resulting bandwidth against the expected
  component-local ordering.
- Run the focused tests with `./build-mt/suanPan -ct "[Constraint]"`, then the full suite with
  `./build-mt/suanPan -ct`.

## Checklist

### Design

- [ ] Chosen method is documented in the class comment: penalty, multiplier, direct modification or
      mixed.
- [ ] Class name, file name and parser token follow the naming of existing constraints.
- [ ] The constraint has a clear notion of target DOFs and validates them.

### Implementation

- [ ] Constructor forwards tag, amplitude, DOF order/component and multiplier size correctly.
- [ ] `initialize()` calls the base class first.
- [ ] `target_dof` ordering matches the local `stiffness` indexing.
- [ ] `set_multiplier_size()` is called before filling `stiffness`/`resistance`.
- [ ] `auxiliary_stiffness` has shape `size x multiplier_size`.
- [ ] `process_resistance()` works for explicit analysis.
- [ ] All four status hooks are implemented when multipliers are used.
- [ ] `deinitialize()` restores reusable state.

### Connectivity

- [ ] `is_connected()` is overridden only for off-diagonal main-matrix coupling.
- [ ] The constraint has targets if it returns true.
- [ ] The flag is false for diagonal-only, auxiliary-only and particle constraints.
- [ ] Derived classes that change the method re-evaluate the inherited flag.
- [ ] The model can actually use banded storage when the flag is true.

### Integration

- [ ] Source added to `Constraint/CMakeLists.txt`.
- [ ] Token and aliases registered in `ConstraintParser.cpp`.
- [ ] Factory mutex taken for every direct write to shared matrices.
- [ ] Example model added and runs.

### Tests

- [ ] Unit test added to `UnitTest/CMakeLists.txt`.
- [ ] Behaviour, not only parsing, is asserted.
- [ ] Connectivity change has a regression test.
- [ ] Focused tests and the full suite pass.
- [ ] `clang-format` applied to changed files only.

## Common pitfalls

- Flagging a multiplier-only constraint: the auxiliary block is not part of the main bandwidth.
- Flagging a constraint with no targets: `get_involving_nodes()` returns nothing, so the flag is a
  no-op.
- Making every node a target to force connectivity: this creates a single clique over all DOFs and
  destroys the ordering.
- Computing `target_dof` in `process()` and expecting `is_connected()` to see it: reordering happens
  earlier.
- Forgetting that `set_multiplier_size()` clears `stiffness` and `resistance`.
- Writing to a factory matrix without its mutex.
- Adding a source file without updating `Constraint/CMakeLists.txt` (nothing is globbed).
- Relying on an empty `dof_component` in `collect_node_dof()`: it returns an empty vector.
- Assuming an empty target means "all nodes" everywhere; only the validation helpers do that.

## File map

| file | role |
| --- | --- |
| `Constraint/Constraint.h`, `Constraint.cpp` | base class storage and accessors |
| `Domain/ConditionalModifier.h`, `ConditionalModifier.cpp` | targets, DOF collection, amplitude, `is_connected` |
| `Domain/Domain.cpp` | RCM reordering, constraint/auxiliary assembly |
| `Constraint/ConstraintParser.cpp` | token registry |
| `Constraint/CMakeLists.txt` | explicit source list |
| `Constraint/BC.cpp` | diagonal and direct-modification examples |
| `Constraint/FixedLength.h` | mixed penalty/multiplier example |
| `Constraint/NodeLine.cpp`, `NodeFacet.cpp` | multi-node coupling examples |
| `Constraint/ParticleCollision.cpp`, `Interaction/Interaction.cpp` | particle and pair-interaction examples |
| `UnitTest/TestSorting.cpp` | RCM tests, useful reference for ordering regressions |
