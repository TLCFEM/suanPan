/*******************************************************************************
 * Copyright (C) 2017-2027 Theodore Chang
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 ******************************************************************************/
/**
 * @fn ElementUtility
 * @brief Common helper functions shared by element implementations.
 *
 * @author tlc
 * @date 30/12/2026
 * @version 0.1.0
 * @file ElementUtility.h
 * @addtogroup Utility
 * @ingroup Element
 * @{
 */

#ifndef SUANPAN_ELEMENT_UTILITY_H
#define SUANPAN_ELEMENT_UTILITY_H

#include <suanPan.h>
#include <utility>

namespace suanpan::element {
    // Columns of the gradient are nodal shape derivatives in physical coordinates.
    [[nodiscard]] sp_mat form_plane_b_matrix(const mat&);
    [[nodiscard]] sp_mat form_solid_b_matrix(const mat&);
    [[nodiscard]] mat quad_shear_stiffness(const mat&);
    [[nodiscard]] const mat& quad_isoparametric_mapping();
    [[nodiscard]] mat form_strain_transformation(const mat&);
    [[nodiscard]] mat form_drilling_shape_function(const vec&, const vec&);
    [[nodiscard]] mat form_drilling_shape_derivative(const vec&, const vec&);
    [[nodiscard]] mat form_drilling_b_matrix(const mat&, const mat&);
    [[nodiscard]] vec form_stress_mode(double, double);
    [[nodiscard]] mat form_triangle_coordinate_matrix(const mat&);
    [[nodiscard]] std::pair<mat::fixed<6, 9>, mat::fixed<6, 9>> form_triangle_membrane_interpolation(const mat&);
    [[nodiscard]] std::pair<mat::fixed<6, 9>, mat::fixed<6, 9>> form_triangle_plate_interpolation(const mat&);
    [[nodiscard]] std::pair<mat::fixed<8, 12>, mat::fixed<8, 12>> form_quad_plate_interpolation(const mat&);
    void accumulate_quad_stiffness(mat&, const mat&, const mat&, double);
    void accumulate_quad_stiffness(mat&, const mat&, const sp_mat&, double);
} // namespace suanpan::element

//! @}

#endif
