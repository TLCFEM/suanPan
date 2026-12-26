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

# VTK visualisation audit

VTK output is available when the project is configured with `-DSP_ENABLE_VTK=ON`.
Each eligible element implements `GetCell`, `GetData` and `GetDeformation` through
`vtkBase`. The VTK parser assigns fields to nodes by their global node tags, so
the point order of a cell only controls connectivity, not data association.

The per-element validation status, including the shape-function findings that
back the extrapolation helpers, is recorded in [`AUDIT.md`](AUDIT.md).

## Cell mapping

| Element family | Element node count | VTK cell |
| --- | --- | --- |
| `B21`, `B21H`, `B31`, `B31OS`, `EB21`, `EB31OS`, `F21`, `F21H`, `F31`, `MVLEM`, `NMB21`, `NMB31`, `T2D2`, `T2D2S`, `T3D2`, `T3D2S` | 2 | `vtkLine` |
| `Particle` | 1 | `vtkVertex` |
| `Allman`, `CAX3`, `CP3`, `CSMT3`, `DCP3`, `DKT3`, `DKTS3` | 3 | `vtkTriangle` |
| `CAX4`, `CINP4`, `CP4`, `CP4I`, `CSMQ4`, `DCP4`, `DKT4`, `GQ12`, `Mindlin`, `NonlocalCP4`, `PCPE4DC`, `PCPE4UC`, `PS`, `QE2`, `S4`, `SGCMQ`, `SGCMS`, `GCMQ` | 4 | `vtkQuad` |
| `C3D4`, `DC3D4` | 4 | `vtkTetra` |
| `CP6`, `CSMT6` | 6 | `vtkQuadraticTriangle` |
| `CAX8`, `CP8`, `CSMQ8`, `PCPE8DC`, `PCPE8UC` | 8 | `vtkQuadraticQuad` |
| `C3D8`, `C3D8I`, `CIN3D8`, `DC3D8`, `NonlocalC3D8` | 8 | `vtkHexahedron` |
| `C3D20` | 20 | `vtkQuadraticHexahedron` |
| `CP5`, `CP7`, `CSMQ5`, `CSMQ6`, `CSMQ7` | 5, 6 or 7 | `vtkPolygon` |

`GCMQ` inherits the cell and deformation of `SGCMQ` and only overrides
`GetData`, so it does not define its own cell.

`vtkPolygon` is used for the five-, six- and seven-node serendipity
quadrilaterals because VTK has no cell type with exactly that point count. The
polygon point order follows the element boundary:

- five nodes: `0, 4, 1, 2, 3`
- six nodes: `0, 4, 1, 5, 2, 3`
- seven nodes: `0, 4, 1, 5, 2, 6, 3`

The permutation is provided by `vtkBase::GetCellPointOrder`. `vtkBase::Setup`
rejects a cell whose point count does not match the element node count, so a
mismatch can never index outside the node encoding.

## Data association and extrapolation

`GetData` returns a six-component field per node. Displacement, velocity and
acceleration are taken directly from the connected nodes. Material fields are
recorded at the integration points and extrapolated to the element nodes.

`Toolbox/shape.h` provides the shared interpolation and extrapolation helpers:
`suanpan::interpolation` evaluates the basis, `suanpan::geometry` holds the
reference node coordinates and the parent-coordinate mapping, and
`suanpan::extrapolation` performs the fit. The basis is a full bilinear
(`{1, x, y, xy}`), biquadratic
(`{1, x, y, x², xy, y², x²y, xy², x²y²}`), trilinear
(`{1, x, y, z, xy, yz, zx, xyz}`), triangle
(`{1, x, y, xy, x², y²}`) or twenty-node serendipity polynomial. Before
fitting, the helper keeps only the columns that are linearly independent at the
available integration points. This makes reduced and selective rules safe:

| Element | Integration | Points | Determined basis |
| --- | --- | --- | --- |
| `CP4` | full | 4 | bilinear, exactly determined |
| `CP4` | reduced | 1 | constant |
| `CP5`, `CP7` | Irons | 5 | bilinear, least squares |
| `CP8` | Irons | 5 | `{1, x, y, x², y²}` |
| `CP8` | reduced | 4 | bilinear |
| `CSMQ4` | full | 4 | bilinear, exactly determined |
| `CSMQ5/6/7` | full | 9 | biquadratic, exactly determined |
| `CSMQ8` | full | 9 | biquadratic, exactly determined |
| `C3D8` | full | 8 | trilinear, exactly determined |
| `C3D8` | selective | 6 | linear |
| `C3D8` | reduced | 1 | constant |
| `CAX3` | single | 1 | constant |
| `CP6`, `CSMT3`, `Allman` | full | 3 | linear, exactly determined |
| `CSMT6` | full | 7 | quadratic triangle, overdetermined least squares |
| `CAX4`, `CINP4`, `PS` | full | 4 | bilinear, exactly determined |
| `CAX8` | full | 9 | biquadratic, exactly determined |
| `CAX8` | reduced | 4 | bilinear, exactly determined |
| `C3D20` | full | 14 | trilinear fallback, overdetermined least squares |
| `C3D20` | reduced | 8 | trilinear, exactly determined |
| `DKT4`, `Mindlin`, `S4`, `SGCMS` | full | 4 | bilinear, exactly determined |

When the selected system is square it is solved directly, otherwise the
pseudo-inverse provides the least-squares solution. A rule that provides more
points than the basis is overdetermined and fitted in the least-squares sense.
This removes the rank-deficient fits that previously occurred for reduced
`CP4`, `CP8`, `QE2`, `PCPE8DC/UC`, `GCMQ`/`SGCMQ` with the `I` scheme and
`C3D8` with the `R` scheme.

## Elements without VTK output

The following elements do not define a VTK cell because they are not
geometrically visualisable or are handled by another object:

- `Contact2D`, `Contact3D`, `Tie`, `Joint`, `Embedded2D`, `Embedded3D`,
  `TranslationConnector2D`, `TranslationConnector3D`.
- `Damper01` to `Damper06`, `Mass`, `Mass2D`, `Mass3D`, `MassPoint2D`,
  `MassPoint3D`, `Spring01`, `Spring02`.
- `SingleSection2D`, `SingleSection3D`.
- `PatchCube`, `PatchQuad`, and the modifiers (for example
  `ElementalNonviscous`), which are not element geometries.

The many parser aliases that only change the arguments of an existing class
(`B21EH`, `B21EL`, `NMB21EH`, `NMB21EL`, `C3D8R`, `CP4R`, `CPE8`, `CPE8R`,
`CPS8`, `DCP3M`, `DCP4M`, `DC3D4M`, `DC3D8M`, `GCMQG`, `GCMQI`, `GCMQL`,
`SGCMQG`, `SGCMQI`, `SGCMQL`) reuse the VTK implementation of the underlying
class.

`EB21` and `EB31OS` are property-only elastic elements. They have no section or
material integration points, so they intentionally emit displacement, velocity
and acceleration only; their material fields remain empty. Every other
element with a geometric cell now recovers a material field, either from its
integration points or from its section records.
