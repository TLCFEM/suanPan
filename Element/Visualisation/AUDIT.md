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

# Element VTK and shape-function audit

This report records the validation of `Toolbox/shape.h` and of the VTK output
implemented by every element. It accompanies the cell mapping documentation in
[`README.md`](README.md).

## Scope

The audit covers:

- the shape and interpolation utilities in `Toolbox/shape.h`;
- the shared VTK helpers in `Element/Visualisation/vtkCommon.h`;
- `GetCell`, `GetCellPointOrder`, `GetData` and `GetDeformation` of every
  element that implements them;
- the data association performed by `vtkBlock::add` in
  `Element/Visualisation/vtkParser.cpp`.

The VTK field layout is fixed by `vtkParser.cpp`: every node receives a
six-component tuple `[ux, uy, uz, rx, ry, rz]`. `GetData` may return fewer rows
for pure translational elements because `vtkBlock::add` resizes the result to
`6 x n`, but elements with rotational or drilling DOFs must remap their rows
explicitly so that the rotation lands in the correct slot.

## Shape utilities

| Utility | Finding | Status |
| --- | --- | --- |
| `interpolation::linear(X, Y)` | Four bilinear terms `{1, x, y, xy}`. Correct. | Validated |
| `interpolation::linear(X, Y, Z)` | The `xyz` term was missing. This also made the separate `hex_basis` in `vtkCommon.h` necessary. | Fixed |
| `interpolation::linear(const Col&)` | Dispatches on the vector size. Two- and three-dimensional calls are now distinguished by the restored term count. | Validated |
| `interpolation::quadratic` | Nine biquadratic terms. Correct. | Validated |
| `interpolation::cubic` | Ten cubic terms. Correct. | Validated |
| `geometry::triangle` | Signed triangle area. Correct. | Reviewed |
| `geometry::shoelace` | Absolute polygon area. Correct. | Validated |
| `shape::truss` | Two- and three-node nodal bases and derivatives. Correct. | Validated |
| `shape::beam` | The order-one derivatives of the two rotation terms had the opposite sign to the finite-difference derivative of the order-zero terms, and the second rotation term had the opposite sign. The function is currently unused by any element. | Fixed |
| `shape::triangle` | Six-node quadratic triangle polynomial basis. Correct. | Reviewed |
| `shape::quad` (4 nodes) | Bilinear nodal basis. Correct. | Validated |
| `shape::quad` (5, 6, 7 nodes) | The midside functions used half the correct weight (`.25` instead of `.5`), so a node did not interpolate its own DOF (the nodal basis error was `0.5`). Partition of unity and linear reproduction still held, which is why the defect was not caught by patch tests. It affects `CP5`, `CP7` and `CSMQ5`/`CSMQ6`/`CSMQ7`. | Fixed |
| `shape::quad` (8 nodes) | Serendipity nodal basis and derivatives. Correct. | Validated |
| `shape::cube` (8 nodes) | Trilinear nodal basis and derivatives. Correct. | Validated |
| `shape::cube` (20 nodes) | Quadratic serendipity nodal basis and derivatives. Correct. | Validated |
| `shape::stress*`, `shape::strain*` | Polynomial stress and strain recovery modes. Reviewed against their element usage. | Reviewed |
| `shape::linear_stress` | Linear stress recovery. Correct. | Reviewed |
| `shape::plate::triangle` | Only the three-node branch is implemented. The six-node branch returns a zero matrix. | No callers |
| `shape::plate::quad` | Placeholder that returns a zero matrix. | No callers |

The automated checks are in `UnitTest/TestShape.cpp`: nodal Kronecker deltas,
partition of unity, finite-difference derivative checks, interpolation term
counts and the trilinear `xyz` term.

## Shared VTK helpers

| Helper | Finding | Status |
| --- | --- | --- |
| `make_polygon` | Allocates the point and id arrays before `vtkBase::Setup` fills them. Correct. | Validated |
| `quad_node_coordinate` | Local coordinates for four- to eight-node quads, matching `shape::quad`. Correct. | Validated |
| `quad_basis` | Bilinear or biquadratic basis using `interpolation`. Correct. | Validated |
| `hex_basis` | Now delegates to `interpolation::linear`, so the polynomial is defined once. | Fixed |
| `hex_node_coordinate` | Standard eight-node hexahedron coordinates. Correct. | Validated |
| `select_basis` | Keeps only the columns that increase the rank at the available integration points. Correct. | Validated |
| `extrapolate` | Square solve when possible, pseudo-inverse least squares otherwise. Validates shapes and rejects empty input. Correct. | Validated |
| `extrapolate_quad` | Bilinear/biquadratic extrapolation for four- to eight-node quads. Correct. | Validated |
| `extrapolate_hex` | Trilinear extrapolation for eight-node hexes. Correct. | Validated |
| `vtkBase::Setup` | Rejects missing cells, point-count mismatches and inconsistent permutations. Correct. | Validated |

The automated checks are in `UnitTest/TestVTK.cpp`: exact reproduction of
bilinear, biquadratic and trilinear fields, reduced rules, the `xyz` term,
serendipity node sets and the `vtkBase::Setup` failure paths.

## Element audit

The status column uses the following meaning.

- **Validated** – the cell and/or the data path has an automated test.
- **Reviewed** – the implementation was checked against the shared rules but
  has no element-specific automated test.
- **Kinematic only** – material fields intentionally return an empty matrix;
  displacement, velocity and acceleration are still emitted.
- **No callers** – the helper is not used by any element, so it was left as is
  rather than changed without a way to exercise it.

### Beam and frame elements

| Element | Cell | Kinematic data | Material data | Status |
| --- | --- | --- | --- | --- |
| `B21` | `vtkLine` | Rows `{0, 1, 5}` = `[ux, uy, rz]` | Section records at the two end integration points | Validated (cell), reviewed (data) |
| `B21H` | `vtkLine` | Same as `B21` | Same as `B21` | Reviewed |
| `B31` | `vtkLine` | Six-component reshape | Section records at the two end integration points | Validated (cell), reviewed (data) |
| `B31OS` | `vtkLine` | First six of seven DOFs, warping dropped | None | Kinematic only |
| `EB21` | `vtkLine` | Rows `{0, 1, 5}` | None | Kinematic only |
| `EB31OS` | `vtkLine` | First six of seven DOFs, warping dropped | None | Kinematic only |
| `F21` | `vtkLine` | Rows `{0, 1, 5}` | Section records at the two end integration points | Reviewed |
| `F21H` | `vtkLine` | Rows `{0, 1, 5}` | Section records at the two end integration points | Reviewed |
| `F31` | `vtkLine` | Six-component reshape | Section records at the two end integration points | Reviewed |
| `MVLEM` | `vtkLine` | Rows `{0, 1, 5}` | None | Kinematic only |
| `NMB21` | `vtkLine` | Rows `{0, 1, 5}` | Section record split over the two nodes | Reviewed |
| `NMB31` | `vtkLine` | Six-component reshape | Section record split over the two nodes | Reviewed |

### Solid elements

| Element | Cell | Kinematic data | Material data | Status |
| --- | --- | --- | --- | --- |
| `C3D4` | `vtkTetra` | Three-component reshape | Element record replicated to all nodes | Validated (cell), reviewed (data) |
| `C3D8` | `vtkHexahedron` | Three-component reshape | Trilinear extrapolation | Validated |
| `C3D8I` | `vtkHexahedron` | Three-component reshape | Trilinear extrapolation | Reviewed |
| `C3D20` | `vtkQuadraticHexahedron` | Three-component reshape | None | Validated (cell), kinematic only |
| `CIN3D8` | `vtkHexahedron` | Three-component reshape | None | Kinematic only |
| `NonlocalC3D8` | `vtkHexahedron` | Mechanical DOFs, plus `NONLOCAL` | Trilinear extrapolation | Reviewed |
| `DC3D4` | `vtkTetra` | Mechanical DOFs, plus `DAMAGE` | Element record replicated to all nodes | Reviewed |
| `DC3D8` | `vtkHexahedron` | Mechanical DOFs, plus `DAMAGE` | Trilinear extrapolation | Reviewed |

The twenty-node ordering was checked against `VTK_QUADRATIC_HEXAHEDRON`: the
eight corners are followed by the twelve edge midpoints in the same sequence
used by suanPan.

### Two-dimensional continuum elements

| Element | Cell | Kinematic data | Material data | Status |
| --- | --- | --- | --- | --- |
| `CP3` | `vtkTriangle` | Two-component reshape | Element record replicated to all nodes | Validated (cell), reviewed (data) |
| `CP4` | `vtkQuad` | Two-component reshape | Bilinear extrapolation | Validated |
| `CP4I` | `vtkQuad` | Two-component reshape | Bilinear fit | Reviewed |
| `CP5` | `vtkPolygon` | Two-component reshape | Bilinear least-squares fit | Validated |
| `CP6` | `vtkQuadraticTriangle` | Two-component reshape | None | Validated (cell), kinematic only |
| `CP7` | `vtkPolygon` | Two-component reshape | Bilinear least-squares fit | Validated |
| `CP8` | `vtkQuadraticQuad` | Two-component reshape | Biquadratic extrapolation | Validated |
| `CAX3` | `vtkTriangle` | Two-component reshape | None | Kinematic only |
| `CAX4` | `vtkQuad` | Two-component reshape | None | Kinematic only |
| `CAX8` | `vtkQuadraticQuad` | Two-component reshape | None | Kinematic only |
| `CSMT3` | `vtkTriangle` | Rows `{0, 1, 5}` = `[ux, uy, urz]` | None | Kinematic only |
| `CSMT6` | `vtkQuadraticTriangle` | Rows `{0, 1, 5}` = `[ux, uy, urz]` | None | Kinematic only |
| `CINP4` | `vtkQuad` | Two-component reshape | None | Kinematic only |
| `PS` | `vtkQuad` | Two-component reshape | None | Kinematic only |
| `Allman` | `vtkTriangle` | Rows `{0, 1, 5}` | None | Validated (cell), kinematic only |
| `GQ12` | `vtkQuad` | Rows `{0, 1, 5}` | Bilinear fit | Reviewed |
| `QE2` | `vtkQuad` | Two-component reshape | Stress/strain recovery plus biquadratic extrapolation | Reviewed |
| `SGCMQ` | `vtkQuad` | Rows `{0, 1, 5}` | Stress recovery plus biquadratic extrapolation | Reviewed |
| `GCMQ` | inherits `SGCMQ` | Rows `{0, 1, 5}` | Stress/strain recovery plus biquadratic extrapolation | Reviewed |
| `NonlocalCP4` | `vtkQuad` | Mechanical DOFs, plus `NONLOCAL` | Bilinear fit | Reviewed |
| `DCP3` | `vtkTriangle` | Mechanical DOFs, plus `DAMAGE` | Element record replicated to all nodes | Reviewed |
| `DCP4` | `vtkQuad` | Mechanical DOFs, plus `DAMAGE` | Bilinear fit | Reviewed |
| `PCPE4DC` | `vtkQuad` | Mechanical DOFs | Bilinear fit | Reviewed |
| `PCPE4UC` | `vtkQuad` | Two-component reshape | Bilinear fit | Reviewed |
| `PCPE8DC` | `vtkQuadraticQuad` | Mechanical DOFs | Biquadratic extrapolation | Reviewed |
| `PCPE8UC` | `vtkQuadraticQuad` | Two-component reshape | Biquadratic extrapolation | Reviewed |
| `CSMQ4` | `vtkQuad` | Rows `{0, 1, 5}` = `[ux, uy, urz]` | Bilinear fit | Validated (cell and remap), reviewed (data) |
| `CSMQ8` | `vtkQuadraticQuad` | Rows `{0, 1, 5}` = `[ux, uy, urz]` | Biquadratic fit | Validated (cell and remap), reviewed (data) |
| `CSMQ5`/`CSMQ6`/`CSMQ7` | `vtkPolygon` | Rows `{0, 1, 5}` = `[ux, uy, urz]` | Biquadratic extrapolation | Validated (cell and remap), reviewed (data) |

The CSM family stores its in-plane drilling rotation in the third local DOF,
not in the sixth. `CSMT3`, `CSMT6`, `CSMQ4`, `CSMQ8` and `CSMQ5`/`CSMQ6`/
`CSMQ7` previously reshaped that slot straight into the vertical translation.
They now remap rows `{0, 1, 5}`, and `UnitTest/TestVTK.cpp` verifies the remap
by prescribing a pure drilling rotation.

### Plate and shell elements

| Element | Cell | Kinematic data | Material data | Status |
| --- | --- | --- | --- | --- |
| `DKT3` | `vtkTriangle` | Rows `{2, 3, 4}` = `[uz, rx, ry]` | Section records averaged to all nodes | Validated (cell), reviewed (data) |
| `DKT4` | `vtkQuad` | Rows `{2, 3, 4}` | None | Validated (cell), kinematic only |
| `Mindlin` | `vtkQuad` | Rows `{2, 3, 4}` | None | Validated (cell), kinematic only |
| `DKTS3` | `vtkTriangle` | Six-component reshape | Section records averaged to all nodes | Validated (cell), reviewed (data) |
| `S4` | `vtkQuad` | Six-component reshape | None | Validated (cell), kinematic only |
| `SGCMS` | `vtkQuad` | Six-component reshape | None | Validated (cell), kinematic only |

The plate elements store their local DOFs as `[w, rx, ry]`. They are therefore
remapped to `[uz, rx, ry]`; a plain reshape would place the rotation in the
translation slots.

### Truss elements

| Element | Cell | Kinematic data | Material data | Status |
| --- | --- | --- | --- | --- |
| `T2D2` | `vtkLine` | Two-component reshape | Element record replicated to all nodes | Validated (cell), reviewed (data) |
| `T2D2S` | `vtkLine` | Two-component reshape | Section record replicated to all nodes | Reviewed |
| `T3D2` | `vtkLine` | Three-component reshape | Element record replicated to all nodes | Validated (cell), reviewed (data) |
| `T3D2S` | `vtkLine` | Three-component reshape | Section record replicated to all nodes | Reviewed |

### Objects without VTK output

`Contact2D`, `Contact3D`, `Tie`, `Joint`, `Embedded2D`, `Embedded3D`,
`TranslationConnector2D`, `TranslationConnector3D`, the damper, mass, spring
and particle elements, `SingleSection2D`, `SingleSection3D`, `PatchCube`,
`PatchQuad` and the modifiers do not implement a geometric cell. They are
either point objects handled by another recorder or have no visualisable
geometry.

Parser aliases inherit the VTK implementation of their base class, for example
`B21EH`, `B21EL`, `NMB21EH`, `NMB21EL`, `C3D8R`, `CP4R`, `CPE8`, `CPE8R`,
`CPS8`, `DCP3M`, `DCP4M`, `DC3D4M`, `DC3D8M`, `GCMQG`, `GCMQI`, `GCMQL`,
`SGCMQG`, `SGCMQI` and `SGCMQL`.

## Residual limitations

1. Several elements are kinematic only: `B31OS`, `EB21`, `EB31OS`, `MVLEM`,
   `C3D20`, `CIN3D8`, `CAX3`, `CAX4`, `CAX8`, `CSMT3`, `CSMT6`, `CP6`,
   `CINP4`, `PS`, `Allman`, `DKT4`, `Mindlin`, `S4` and `SGCMS`. Nodal recovery
   is not implemented for them, so material fields are not emitted.
2. `C3D20` currently uses a direct three-component reshape and has no
   twenty-node material extrapolation. A trilinear fit would not be
   consistent with its quadratic field, so it is left kinematic only.
3. `CP5` and `CP7` fit a bilinear field to their five Irons points. This is a
   least-squares choice rather than an exact nodal recovery; the biquadratic
   helper is used by the nine-point `CSMQ` family.
4. `DKT3`, `DKT4` and `Mindlin` emit a section-average material field rather
   than a nodal recovery.
5. `shape::plate::triangle` and `shape::plate::quad` are unused placeholders.
   Only the three-node `shape::plate::triangle` branch is populated, so they
   were left untouched to avoid changing dead code.

## Validation evidence

```bash
# VTK-enabled Release build
cmake --build /tmp/opencode/vtk-config-test --target suanPan -j12
/tmp/opencode/vtk-config-test/suanPan -ct "[Utility.Shape]"
/tmp/opencode/vtk-config-test/suanPan -ct "[VTK]"
/tmp/opencode/vtk-config-test/suanPan -ct

# VTK-disabled Release build
cmake --build /tmp/opencode/novtk --target suanPan -j12
/tmp/opencode/novtk/suanPan -ct "[Utility.Shape]"
```

At the time of writing, the shape checks pass with 1234 assertions, the VTK
checks pass with 1254 assertions, and the complete Catch2 suite passes with
1881745 assertions in 245 test cases. The `CP5` and `CP7` examples still
reproduce their documented displacements after the midside-weight fix.
