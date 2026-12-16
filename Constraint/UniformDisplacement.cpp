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

#include "UniformDisplacement.h"

#include <Domain/Factory.hpp>

UniformDisplacement::UniformDisplacement(const unsigned T, uvec&& N, const Node::DOF D)
    : Constraint(T, 0, {}, {D}, 0) { target_node = std::move(N); }

GroupUniformDisplacement::GroupUniformDisplacement(const unsigned T, uvec&& N, const Node::DOF D)
    : GroupModifier(std::move(N))
    , UniformDisplacement(T, {}, D) {}

int GroupUniformDisplacement::initialize(const shared_ptr<DomainBase>& D) {
    target_node = update_object_tag(D);

    return UniformDisplacement::initialize(D);
}

int UniformDisplacement::initialize(const shared_ptr<DomainBase>& D) {
    if(SUANPAN_SUCCESS != Constraint::initialize(D)) return SUANPAN_FAIL;

    if(!validate_node(D)) return SUANPAN_FAIL;

    target_dof = collect_node_dof(D);

    if(target_dof.n_elem < 2) return SUANPAN_FAIL;

    set_multiplier_size(static_cast<unsigned>(target_dof.n_elem) - 1u);

    trial_lambda.zeros(lagrangian_size);
    current_lambda.zeros(lagrangian_size);

    return SUANPAN_SUCCESS;
}

int UniformDisplacement::process(const shared_ptr<DomainBase>& D) {
    auxiliary_stiffness.zeros(D->get_factory()->get_size(), lagrangian_size);

    for(uword I{1}, J{0}; I < target_dof.n_elem; ++I, ++J) {
        auxiliary_stiffness(target_dof(0), J) = -1.;
        auxiliary_stiffness(target_dof(I), J) = 1.;
    }

    auxiliary_resistance = auxiliary_stiffness.t() * D->get_factory()->get_trial_displacement();

    return SUANPAN_SUCCESS;
}

void UniformDisplacement::update_status(const vec& i_lambda) { trial_lambda += i_lambda; }

void UniformDisplacement::commit_status() { current_lambda = trial_lambda; }

void UniformDisplacement::clear_status() { current_lambda = trial_lambda.zeros(); }

void UniformDisplacement::reset_status() { trial_lambda = current_lambda; }
