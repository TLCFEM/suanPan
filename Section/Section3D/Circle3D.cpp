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

#include "Circle3D.h"

#include <Domain/DomainBase.h>
#include <Material/Material1D/Material1D.h>
#include <Toolbox/IntegrationPlan.h>

Circle3D::Circle3D(const unsigned T, const double R, const unsigned M, const unsigned S, vec&& EC)
    : Section3D::Clone<Circle3D>(T, M, R * R * datum::pi, std::move(EC))
    , radius(R)
    , int_pt_num(std::clamp(S, 2u, 20u)) {}

int Circle3D::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get_material(material_tag);

    access::rw(linear_density) = area * material_proto->get_density();

    // Pair opposite fibres so symmetric nonlinear stresses cancel in pure bending.
    const auto pairs = std::max(2u, (int_pt_num + 1u) / 2u);
    const IntegrationPlan plan(1, int_pt_num, IntegrationPlan::Type::GAUSS);

    int_pt.clear();
    int_pt.reserve(std::size_t{2} * pairs * plan.n_rows);
    for(unsigned I{0}; I < pairs; ++I) {
        const auto angle = datum::pi * I / pairs;
        for(unsigned J{0}; J < plan.n_rows; ++J) {
            const auto fraction = .5 * (plan(J, 0) + 1.);
            const auto r = radius * fraction;
            const auto y = cos(angle) * r, z = sin(angle) * r;
            const auto weight = plan.weight(J) * fraction * area / (2. * pairs);
            int_pt.emplace_back(y, z, weight, material_proto->unique_copy());
            int_pt.emplace_back(-y, -z, weight, material_proto->unique_copy());
        }
    }

    initialize_stiffness();

    return SUANPAN_SUCCESS;
}

void Circle3D::print() {
    suanpan_info("A 3D circular section.\n");
}
