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

#include "ElementTemplate.h"

#include <Domain/DomainBase.h>
#include <Element/ElementUtility.h>
#include <Material/Material2D/Material2D.h>

// A three-node constant-strain triangle with two translations per node.
ElementTemplate::ElementTemplate(const unsigned T, uvec&& NT, const unsigned MT, const double TH)
    : MaterialElement2D(T, m_node, m_dof, std::move(NT), uvec{MT}, false, {Node::DOF::U1, Node::DOF::U2})
    , thickness(TH) {}

int ElementTemplate::initialize(const shared_ptr<DomainBase>& D) {
    // initialize_base has checked the nodes and material type. Each element owns its history.
    m_material = D->get<Material>(material_tag(0))->unique_copy();

    // Each row is [1, x, y]. The last two rows of the inverse give the shape gradients.
    mat coordinates(m_node, m_node, fill::ones);
    coordinates.cols(1, 2) = get_coordinate(m_dof);
    area = .5 * det(coordinates);
    const mat inverse = inv(coordinates);
    strain_mat = suanpan::element::form_plane_b_matrix(inverse.tail_rows(2));

    trial_stiffness = current_stiffness = initial_stiffness = area * thickness * strain_mat.t() * m_material->get_initial_stiffness() * strain_mat;
    return SUANPAN_SUCCESS;
}

int ElementTemplate::update_status() {
    if(m_material->update_trial_status(strain_mat * get_trial_displacement()) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

    trial_stiffness = area * thickness * strain_mat.t() * m_material->get_trial_stiffness() * strain_mat;
    trial_resistance = area * thickness * strain_mat.t() * m_material->get_trial_stress();
    return SUANPAN_SUCCESS;
}

// Elements with their own history must also commit, clear and reset that state.
int ElementTemplate::commit_status() { return m_material->commit_status(); }

int ElementTemplate::clear_status() { return m_material->clear_status(); }

int ElementTemplate::reset_status() { return m_material->reset_status(); }
