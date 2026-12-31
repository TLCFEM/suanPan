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

    // Equally spaced angles give zero first moments and equal bending inertias.
    const auto sectors = std::max(3u, int_pt_num);
    const IntegrationPlan plan(1, int_pt_num, IntegrationPlan::Type::GAUSS);

    int_pt.clear();
    int_pt.reserve(sectors * plan.n_rows);
    for(unsigned I{0}; I < sectors; ++I) {
        const auto angle = 2. * datum::pi * I / sectors;
        for(unsigned J{0}; J < plan.n_rows; ++J) {
            const auto fraction = .5 * (plan(J, 0) + 1.);
            const auto r = radius * fraction;
            int_pt.emplace_back(cos(angle) * r, sin(angle) * r, plan.weight(J) * fraction * area / sectors, material_proto->unique_copy());
        }
    }

    initialize_stiffness();

    return SUANPAN_SUCCESS;
}

void Circle3D::print() {
    suanpan_info("A 3D circular section.\n");
}
