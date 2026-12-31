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

#include "Circle2D.h"

#include <Domain/DomainBase.h>
#include <Material/Material1D/Material1D.h>

Circle2D::Circle2D(const unsigned T, const double R, const unsigned M, const unsigned S, const double EC)
    : Section2D::Clone<Circle2D>(T, M, R * R * datum::pi, EC)
    , radius(R)
    , int_pt_num(std::clamp(S, 2u, 20u)) {}

int Circle2D::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get_material(material_tag);

    access::rw(linear_density) = area * material_proto->get_density();

    // Gauss-Chebyshev quadrature of the second kind includes the chord length.
    const auto step = datum::pi / (int_pt_num + 1.);
    int_pt.clear();
    int_pt.reserve(int_pt_num);
    for(unsigned I{1}; I <= int_pt_num; ++I) {
        const auto angle = I * step;
        const auto half_chord = radius * sin(angle);
        int_pt.emplace_back(radius * cos(angle), 2. * step * half_chord * half_chord, material_proto->unique_copy());
    }

    initialize_stiffness();

    return SUANPAN_SUCCESS;
}

void Circle2D::print() {
    suanpan_info("A 2D circular section.\n");
}
