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

#include "Spring02.h"

#include <Domain/DomainBase.h>
#include <Element/Utility/Axial.h>
#include <Material/Material.h>

Spring02::Spring02(const unsigned T, uvec&& NT, const unsigned MT)
    : MaterialElement1D(T, s_node, s_dof, std::move(NT), uvec{MT}, false, {Node::DOF::U1, Node::DOF::U2}) {}

int Spring02::initialize(const shared_ptr<DomainBase>& D) {
    s_material = suanpan::unique_copy(D->get<Material>(material_tag(0)));

    const auto t_coord = get_coordinate(2);

    direction_cosine = (t_coord.row(1) - t_coord.row(0)).t();

    if(const auto length = norm(direction_cosine); length > 1E-10) direction_cosine /= length * length;

    suanpan::element::assemble_axial_matrix(initial_stiffness, direction_cosine, s_material->get_initial_stiffness());
    trial_stiffness = current_stiffness = initial_stiffness;

    return SUANPAN_SUCCESS;
}

int Spring02::update_status() {
    const auto deformation = suanpan::element::axial_motion(direction_cosine, get_trial_displacement());
    const auto rate = suanpan::element::axial_motion(direction_cosine, get_trial_velocity());
    if(SUANPAN_SUCCESS != s_material->update_trial_status(deformation, rate)) return SUANPAN_FAIL;

    suanpan::element::assemble_axial_matrix(trial_stiffness, direction_cosine, s_material->get_trial_stiffness());

    suanpan::element::assemble_axial_force(trial_resistance, direction_cosine, s_material->get_trial_stress());

    return SUANPAN_SUCCESS;
}

int Spring02::commit_status() { return s_material->commit_status(); }

int Spring02::clear_status() { return s_material->clear_status(); }

int Spring02::reset_status() { return s_material->reset_status(); }

std::vector<vec> Spring02::record(const OutputType P) const { return s_material->record(P); }

void Spring02::print() {
    suanpan_info("A spring element that uses strain as basic quantity. The material model used shall be based on displacement-force relationship.\n");
    if(!is_initialized()) return;
    suanpan_info("Material:\n");
    s_material->print();
}
