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

#include "Damper01.h"

#include <Domain/DomainBase.h>
#include <Element/Utility/Axial.h>
#include <Material/Material1D/Material1D.h>

Damper01::Damper01(const unsigned T, uvec&& NT, const unsigned D, const unsigned DIM)
    : MaterialElement1D(T, d_node, DIM, std::move(NT), uvec{D}, false, suanpan::translational(DIM)) { modify_viscous = false; }

int Damper01::initialize(const shared_ptr<DomainBase>& D) {
    damper = D->get<Material>(material_tag(0))->unique_copy();

    const mat coord = get_coordinate();

    direction_cosine = normalise(coord.row(1) - coord.row(0)).t();

    access::rw(damper->get_current_strain()) = vec{suanpan::element::axial_motion(direction_cosine, get_current_displacement())};
    access::rw(damper->get_current_strain_rate()) = vec{suanpan::element::axial_motion(direction_cosine, get_current_velocity())};

    suanpan::element::assemble_axial_matrix(initial_viscous, direction_cosine, damper->get_initial_damping());

    trial_viscous = current_viscous = initial_viscous;

    if(!damper->get_initial_stiffness().empty()) {
        suanpan::element::assemble_axial_matrix(initial_stiffness, direction_cosine, damper->get_initial_stiffness());

        trial_stiffness = current_stiffness = initial_stiffness;
    }

    return SUANPAN_SUCCESS;
}

int Damper01::update_status() {
    const auto deformation = suanpan::element::axial_motion(direction_cosine, get_trial_displacement());
    const auto rate = suanpan::element::axial_motion(direction_cosine, get_trial_velocity());
    if(SUANPAN_SUCCESS != damper->update_trial_status(deformation, rate)) return SUANPAN_FAIL;

    suanpan::element::assemble_axial_force(trial_resistance, direction_cosine, damper->get_trial_stress());

    suanpan::element::assemble_axial_matrix(trial_viscous, direction_cosine, damper->get_trial_damping());

    if(!damper->get_trial_stiffness().empty()) {
        suanpan::element::assemble_axial_matrix(trial_stiffness, direction_cosine, damper->get_trial_stiffness());
    }

    return SUANPAN_SUCCESS;
}

int Damper01::commit_status() { return damper->commit_status(); }

int Damper01::clear_status() { return damper->clear_status(); }

int Damper01::reset_status() { return damper->reset_status(); }

std::vector<vec> Damper01::record(const OutputType P) const { return damper->record(P); }

void Damper01::print() {
    suanpan_info("A viscous damper element using displacement and velocity as basic quantities.\n");
}

int Damper05::update_status() {
    if(SUANPAN_SUCCESS != damper->update_trial_status(0., suanpan::element::axial_motion(direction_cosine, get_trial_velocity()))) return SUANPAN_FAIL;

    suanpan::element::assemble_axial_force(trial_viscous_force, direction_cosine, damper->get_trial_stress());

    suanpan::element::assemble_axial_matrix(trial_viscous, direction_cosine, damper->get_trial_damping());

    return SUANPAN_SUCCESS;
}
