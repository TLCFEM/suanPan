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

#include "RelIncreDisp.h"

#include <Domain/DomainBase.h>
#include <Domain/Factory.hpp>

RelIncreDisp::RelIncreDisp(const unsigned T, const double E, const unsigned M, const bool P)
    : Converger::Clone<RelIncreDisp>(T, E, M, P) {}

bool RelIncreDisp::is_converged(const unsigned counter) {
    auto& W = get_domain().lock()->get_factory();

    const auto denominator = suanpan::inf_norm(W->get_incre_displacement() + W->get_ninja());
    if(0u == counter) check_relative_reference(denominator);

    const auto rel_incre_disp = suanpan::inf_norm(W->get_ninja()) / denominator;
    set_error(std::isfinite(rel_incre_disp) ? rel_incre_disp : 1.);
    set_conv_flag(get_tolerance() > get_error());

    if(is_print())
        suanpan_info("--> Relative Incremental Displacement: {:.5E}.\n", get_error());

    return get_conv_flag();
}
