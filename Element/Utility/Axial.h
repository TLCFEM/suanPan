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

#ifndef SUANPAN_ELEMENT_AXIAL_H
#define SUANPAN_ELEMENT_AXIAL_H

#include <suanPan.h>

namespace suanpan::element {
    // Subtract before projection to retain small differences under rigid translation.
    [[nodiscard]] inline double axial_motion(const vec& axis, const vec& motion) {
        return dot(axis, motion.tail(axis.n_elem) - motion.head(axis.n_elem));
    }

    inline void assemble_axial_force(vec& force, const vec& axis, const vec& stress) {
        force.set_size(2 * axis.n_elem);
        force.tail(axis.n_elem) = axis * stress;
        force.head(axis.n_elem) = -force.tail(axis.n_elem);
    }

    inline void assemble_axial_matrix(mat& matrix, const vec& axis, const mat& tangent) {
        const auto n = axis.n_elem;
        matrix.set_size(2 * n, 2 * n);
        const span first(0, n - 1), second(n, 2 * n - 1);
        matrix(first, first) = axis * tangent * axis.t();
        matrix(second, second) = matrix(first, first);
        matrix(first, second) = -matrix(first, first);
        matrix(second, first) = matrix(first, second);
    }
} // namespace suanpan::element

#endif
