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

#pragma once

#include <Toolbox/tensor.h>
#include <utility>

namespace suanpan::element {
    // Columns of the gradient are nodal shape derivatives in physical coordinates.
    [[nodiscard]] sp_mat form_plane_b_matrix(const mat&);
    [[nodiscard]] sp_mat form_solid_b_matrix(const mat&);

    // Derivative of Green-Lagrange strain in the same engineering order as the linear B matrices.
    template<unsigned D> void form_nonlinear_b_matrix(mat& B, const mat& F, const mat& pn) {
        static_assert(D == 2 || D == 3);
        B.set_size(D == 2 ? 3 : 6, D * pn.n_cols);
        for(uword a = 0; a < pn.n_cols; ++a)
            for(unsigned i = 0; i < D; ++i) {
                const auto c = D * a + i;
                B(0, c) = F(i, 0) * pn(0, a);
                B(1, c) = F(i, 1) * pn(1, a);
                B(D, c) = F(i, 0) * pn(1, a) + F(i, 1) * pn(0, a);
                if constexpr(D == 3) {
                    B(2, c) = F(i, 2) * pn(2, a);
                    B(4, c) = F(i, 1) * pn(2, a) + F(i, 2) * pn(1, a);
                    B(5, c) = F(i, 2) * pn(0, a) + F(i, 0) * pn(2, a);
                }
            }
    }

    // Displacements and reference shape derivatives both have one column per node.
    template<unsigned D> [[nodiscard]] vec form_green_strain(mat& B, const mat& displacement, const mat& pn) {
        const mat F = eye(D, D) + displacement * pn.t();
        form_nonlinear_b_matrix<D>(B, F, pn);
        return tensor::strain::to_voigt(tensor::strain::to_green(F));
    }

    // Each nodal block is a scalar multiple of the identity for second Piola-Kirchhoff stress.
    template<unsigned D> void accumulate_geometric_stiffness(mat& K, const mat& pn, const vec& stress, const double weight) {
        static_assert(D == 2 || D == 3);
        const mat SG = weight * tensor::stress::to_tensor(stress) * pn;
        for(uword a = 0; a < pn.n_cols; ++a)
            for(uword b = a; b < pn.n_cols; ++b) {
                const auto factor = dot(pn.col(b), SG.col(a));
                for(unsigned i = 0; i < D; ++i) {
                    K(D * a + i, D * b + i) += factor;
                    if(a != b) K(D * b + i, D * a + i) += factor;
                }
            }
    }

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
