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

#ifndef SUANPAN_CONSISTENTMASS_HPP
#define SUANPAN_CONSISTENTMASS_HPP

#include <Element/Utility/MatrixModifier.hpp>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

namespace suanpan::element {
    // Translational quadrilaterals and bricks. Reduced stiffness rules sample
    // fewer points than nodes, so their shape products cannot give full rank.
    template<unsigned Dim, unsigned OrderGauss> void assemble_mass_and_body_force(mat& mass_matrix, mat& force, const mat& coordinates, const auto& points, const double density, const double thickness = 1.) {
        const auto size = coordinates.n_rows * Dim;
        force.zeros(size, Dim);
        if(density > 0.) mass_matrix.zeros(size, size);

        const auto evaluate = [&](const vec& coor, const Order order) {
            if constexpr(Dim == 2) return shape::quad(coor, order, coordinates.n_rows);
            else return shape::cube(coor, order, coordinates.n_rows);
        };
        const auto assemble = [&](const vec& coor, const double weight) {
            const auto n = evaluate(coor, Order::FUN);
            body_force::assemble(force, thickness * weight * n, Dim);
            if(density > 0.) mass::assemble(mass_matrix, n, density * thickness * weight, Dim);
        };

        if(points.size() >= coordinates.n_rows) {
            for(const auto& point : points) assemble(point.coor, point.weight);
            return;
        }

        const IntegrationPlan plan(Dim, OrderGauss, IntegrationPlan::Type::GAUSS);
        for(unsigned I{0}; I < plan.n_rows; ++I) {
            const vec coor = plan.coor(I).t();
            assemble(coor, plan.weight(I) * det(evaluate(coor, Order::DER) * coordinates));
        }
    }
} // namespace suanpan::element

#endif
