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

#ifndef SUANPAN_VISUALISATION_PLANAR_H
#define SUANPAN_VISUALISATION_PLANAR_H

#include <suanPan.h>

namespace suanpan::element {
    // Map planar translations and the out-of-plane rotation to six VTK components.
    [[nodiscard]] inline mat expand_planar_dofs(const vec& values) {
        const auto nodes = values.n_elem / 3;
        mat data(6, nodes, fill::zeros);
        data.rows(uvec{0, 1, 5}) = reshape(values, 3, nodes);
        return data;
    }
} // namespace suanpan::element

#endif
