<!--
  Copyright (C) 2017-2027 Theodore Chang

  This program is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with this program. If not, see <http://www.gnu.org/licenses/>.
-->

# Consistent mass and uniform body force

The audit covers elements implementing both operators. For each interpolation
family, integrate the shape products for mass and the shapes for load, including
the physical volume factor. Compare the mass matrix in relative Frobenius norm
and the nodal load vector in relative Euclidean norm. A uniform acceleration
also checks the row sums of the translational mass blocks. Correct total mass
alone can hide missing modes.

## Reduced stiffness rules

The reference square and cube span −1 to 1 in each coordinate. The distorted
samples add `0.15 sin(3i + 5j + 1)` to coordinate j of node i, indexed from zero
in suanPan order. The reference uses six Gauss points per axis. The first four
numerical columns describe the previous reduced rule. Rank is per translation.
The last two columns use the full Gauss rule on the distorted sample.
All entries except rank are percentages.

| Element and stiffness rule | Rank | Regular mass | Distorted mass | Distorted load | New mass | New load |
|---|---:|---:|---:|---:|---:|---:|
| CP4, one point | 1/4 | 43.589 | 43.886 | 4.221 | 0 | 0 |
| CP8, five-point Irons | 5/8 | 30.893 | 30.971 | 2.936 | 0.077 | 0 |
| C3D8, one point | 1/8 | 52.058 | 52.256 | 3.945 | 0.025 | 0 |
| C3D8, six-point Irons | 4/8 | 16.733 | 16.896 | 0.577 | 0.025 | 0 |
| C3D20, fourteen-point Irons | 14/20 | 5.758 | 6.419 | 0.907 | 0.249 | 0.0055 |

All five reduced rules integrate the regular load to roundoff. The replacement
rules give full rank and roundoff error on regular geometry. They use two
points per axis for linear shapes and three for quadratic shapes. Full stiffness
variants reuse their stored points. See `UnitTest/TestElementMass.cpp` for
the geometry, rank, load and matrix regression checks.

## Rules by interpolation family

G2 and G3 denote two and three Gauss points per axis. T2 through T5 denote
triangle rules by polynomial degree. Errors below are percentages for mass
and load on the same distorted samples unless otherwise specified. Zero means
exact by degree or within roundoff. These are examples, not worst-case bounds.

| Elements | Rule and assessment |
|---|---|
| CP3, CSMT3, DCP3, C3D4, DC3D4 | Exact simplex mass and centroid load. Centroid sampling alone would give rank one for mass. |
| CP4, CSMQ4, PS, QE2, NonlocalCP4, DCP4, PCPE4DC, PCPE4UC | G2 exact even for bilinear distortion. Phase fractions and density factors scale the same shape integrals. |
| CP5, CSMQ5 | G3, 0.273 mass and zero load. |
| CSMQ6 | G3, 0.236 mass and zero load. |
| CP7, CSMQ7 | G3, 0.067 mass and zero load. |
| CP8, CSMQ8, PCPE8DC, PCPE8UC | G3, 0.077 mass and zero load. |
| C3D8, C3D8I, NonlocalC3D8, DC3D8 | G2, 0.025 mass and zero load. C3D8I uses incompatible stiffness modes and is distinct from the Irons option. |
| C3D20 | G3, 0.249 mass and 0.0055 load. |
| CP6, CSMT6 | T4 and T5 respectively integrate quadratic interpolation exactly. Reusing CP6 edge midpoints for mass would give 92.23% error. Moving the first edge node from halfway to 40% along the edge also gives 8.84% load error with the former CP6 rule. Both operators now use T4. |
| CAX3 | T3 exactly includes the linear radius. The centroid stiffness point alone would give rank one. |
| CAX4 | G2 stiffness and load, G3 mass. The radius raises the mass degree to four. G2 would give 0.409% mass error on the distorted CAX4 unit test. Retain the existing exact mass rule. |
| GQ12, GCMQ, SGCMQ | G3 or four-point Lobatto per axis integrates drilling products exactly. On the reference square, reusing five-point Irons or three-point Lobatto would give 12.28% or 3.01% mass error. Keep G3 for Irons mass and load. Lobatto now uses four points per axis throughout. |
| DKT3, DKT4, Mindlin | T2, G3 and G2 respectively. The transverse and rotary mass blocks and transverse load are exact with the stiffness points. |
| DKTS3 | T4 integrates both the quadratic membrane and linear plate fields exactly. Three stiffness points can sample at most six independent in-plane displacement values for nine membrane unknowns. |
| S4, SGCMS | G3 is exact for both drilling and plate terms on the local quadrilateral. |
| PatchQuad, PatchCube | Degree plus one per axis per span is exact for affine polynomial patches. For the rational samples below, mass errors are 0.893% and 1.107%, load errors 0.076% and 0.093%. |

The patch check uses a single quadratic Bézier span per direction with
control coordinates (0, 0.5, 1) and tensor products of weights (1, 1.1, 1).
Twelve Gauss points per axis supply the reference. Four points reduce the
mass errors to 0.031% and 0.038%, but sharing that rule increases material
points from 9 to 16 or 27 to 64 per span. Retain the shared degree-plus-one
rule for these modest errors. Strong weight variation or distortion warrants
a separate convergence check.
