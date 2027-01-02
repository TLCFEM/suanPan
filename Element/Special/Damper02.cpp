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

#include "Damper02.h"

#include <Domain/DomainBase.h>
#include <Element/Utility/Axial.h>
#include <Material/Material1D/Viscosity/Maxwell.h>

Damper02::Damper02(const unsigned T, uvec&& NT, const unsigned DT, const unsigned ST, const bool UM, const unsigned PC, const double BT, const unsigned DIM)
    : MaterialElement1D(T, d_node, DIM, std::move(NT), {}, false, suanpan::translational(DIM))

    , device(std::make_unique<Maxwell>(0, DT, ST, UM, PC, BT)) { modify_viscous = false; }

int Damper02::initialize(const shared_ptr<DomainBase>& D) {
    if(SUANPAN_SUCCESS != device->initialize_base(D) || SUANPAN_SUCCESS != device->initialize(D)) return SUANPAN_FAIL;

    const mat coord = get_coordinate();

    direction_cosine = normalise(coord.row(1) - coord.row(0)).t();

    access::rw(device->get_current_strain()) = vec{suanpan::element::axial_motion(direction_cosine, get_current_displacement())};
    access::rw(device->get_current_strain_rate()) = vec{suanpan::element::axial_motion(direction_cosine, get_current_velocity())};

    suanpan::element::assemble_axial_matrix(initial_viscous, direction_cosine, device->get_initial_damping());

    suanpan::element::assemble_axial_matrix(initial_stiffness, direction_cosine, device->get_initial_stiffness());

    trial_viscous = current_viscous = initial_viscous;
    trial_stiffness = current_stiffness = initial_stiffness;

    return SUANPAN_SUCCESS;
}

int Damper02::update_status() {
    const auto deformation = suanpan::element::axial_motion(direction_cosine, get_trial_displacement());
    const auto rate = suanpan::element::axial_motion(direction_cosine, get_trial_velocity());
    if(SUANPAN_SUCCESS != device->update_trial_status(deformation, rate)) return SUANPAN_FAIL;

    suanpan::element::assemble_axial_force(trial_resistance, direction_cosine, device->get_trial_stress());

    suanpan::element::assemble_axial_matrix(trial_viscous, direction_cosine, device->get_trial_damping());

    suanpan::element::assemble_axial_matrix(trial_stiffness, direction_cosine, device->get_trial_stiffness());

    return SUANPAN_SUCCESS;
}

int Damper02::commit_status() { return device->commit_status(); }

int Damper02::clear_status() { return device->clear_status(); }

int Damper02::reset_status() { return device->reset_status(); }

std::vector<vec> Damper02::record(const OutputType P) const { return device->record(P); }

void Damper02::print() {
    suanpan_info("A viscous damper element using displacement and velocity as basic quantities.\n");
}
