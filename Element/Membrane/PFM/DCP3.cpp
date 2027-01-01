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

#include "DCP3.h"

#include <Domain/DomainBase.h>
#include <Element/Utility/MatrixModifier.hpp>
#include <Material/Material2D/Material2D.h>

const uvec DCP3::u_dof{0, 1, 3, 4, 6, 7};
const uvec DCP3::d_dof{2, 5, 8};

DCP3::DCP3(const unsigned T, uvec&& NT, const unsigned MT, const double CL, const double RR, const double TH, const bool MN)
    : MaterialElement2D(T, m_node, m_dof, std::move(NT), uvec{MT}, false, {Node::DOF::U1, Node::DOF::U2, Node::DOF::DAMAGE})
    , monolithic(MN)
    , release_rate(RR)
    , thickness(TH) { access::rw(characteristic_length) = CL; }

int DCP3::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    if(PlaneType::E == material_proto->get_plane_type()) suanpan::hacker(thickness) = 1.;

    m_material = material_proto->unique_copy();

    mat ele_coor(m_node, m_node);
    ele_coor.col(0).fill(1.);
    ele_coor.cols(1, 2) = get_coordinate(2);

    access::rw(area) = .5 * det(ele_coor);

    if(characteristic_length < 0.) access::rw(characteristic_length) = 2. * std::sqrt(area);

    const mat inv_coor = inv(ele_coor);
    pn_mat = inv_coor.rows(1, 2);

    n_mat = mean(ele_coor) * inv_coor;
    // Exact average of N^T N over the linear simplex.
    shape_product = (ones<mat>(m_node, m_node) + eye<mat>(m_node, m_node)) / (m_node * (m_node + 1.));

    b_mat.zeros(3, 6);
    for(unsigned J{0}, K{0}, L{1}; J < m_node; ++J, K += 2, L += 2) {
        b_mat(0, K) = b_mat(2, L) = pn_mat(0, J);
        b_mat(2, K) = b_mat(1, L) = pn_mat(1, J);
    }
    initial_stiffness.zeros(m_size, m_size);
    initial_stiffness(u_dof, u_dof) = b_mat.t() * m_material->get_initial_stiffness() * b_mat;
    initial_stiffness(d_dof, d_dof) = release_rate / characteristic_length * shape_product + release_rate * characteristic_length * pn_mat.t() * pn_mat;
    trial_stiffness = current_stiffness = initial_stiffness *= area * thickness;

    if(const auto density = material_proto->get_density(); density > 0.) {
        initial_mass.zeros(m_size, m_size);
        const auto off_mass = density * thickness * area / 12.;
        for(unsigned J{0}; J < m_node; ++J)
            for(unsigned K{0}; K < m_node; ++K) {
                const auto mass = (J == K ? 2. : 1.) * off_mass;
                for(unsigned L{0}; L < 2; ++L) initial_mass(J * m_dof + L, K * m_dof + L) = mass;
            }
        ConstantMass(this);
    }

    body_force.zeros(m_size, m_dof);
    suanpan::body_force::assemble(body_force, thickness * area * n_mat, 2);

    return SUANPAN_SUCCESS;
}

int DCP3::update_status() {
    vec t_strain(3, fill::zeros), t_damage(m_node);
    for(unsigned I{0}; I < m_node; ++I) {
        const auto& t_disp = node_ptr[I].lock()->get_trial_displacement();
        t_strain(0) += t_disp(0) * pn_mat(0, I);
        t_strain(1) += t_disp(1) * pn_mat(1, I);
        t_strain(2) += t_disp(0) * pn_mat(1, I) + t_disp(1) * pn_mat(0, I);
        t_damage(I) = t_disp(2);
    }

    if(m_material->update_trial_status(t_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

    const vec intact = 1. - t_damage;
    const vec weighted_intact = shape_product * intact;
    const auto damage = std::min(1., dot(intact, weighted_intact) + std::numeric_limits<float>::epsilon());

    trial_stiffness.zeros(m_size, m_size);
    trial_resistance.zeros(m_size);

    trial_h = .5 * dot(m_material->get_trial_strain(), m_material->get_trial_stress());

    auto actual_h = current_h;
    if(trial_h < current_h) trial_h = current_h;
    else if(monolithic) {
        trial_stiffness(u_dof, d_dof) = -2. * b_mat.t() * m_material->get_trial_stress() * weighted_intact.t();
        trial_stiffness(d_dof, u_dof) = trial_stiffness(u_dof, d_dof).t();
        actual_h = trial_h;
    }

    trial_stiffness(u_dof, u_dof) = damage * b_mat.t() * m_material->get_trial_stiffness() * b_mat;
    trial_stiffness(d_dof, d_dof) = shape_product * (2. * actual_h + release_rate / characteristic_length) + release_rate * characteristic_length * pn_mat.t() * pn_mat;

    trial_resistance(u_dof) = damage * b_mat.t() * m_material->get_trial_stress();
    trial_resistance(d_dof) = trial_stiffness(d_dof, d_dof) * t_damage - 2. * actual_h * n_mat.t();

    trial_stiffness *= area * thickness;
    trial_resistance *= area * thickness;

    return SUANPAN_SUCCESS;
}

int DCP3::commit_status() {
    current_h = trial_h;
    return m_material->commit_status();
}

int DCP3::clear_status() {
    current_h = trial_h = 0.;
    return m_material->clear_status();
}

int DCP3::reset_status() {
    trial_h = current_h;
    return m_material->reset_status();
}

std::vector<vec> DCP3::record(const OutputType P) const {
    if(OutputType::DAMAGE == P) return {get_current_displacement()(d_dof)};

    return m_material->record(P);
}

void DCP3::print() {
    suanpan_info("DCP3 element connects nodes:", node_encoding);
    if(!is_initialized()) return;
    suanpan_info("Material:\n");
    m_material->print();
}

#ifdef SUANPAN_VTK
#include <vtkTriangle.h>

vtkSmartPointer<vtkCell> DCP3::GetCell() const { return vtkSmartPointer<vtkTriangle>::New(); }

mat DCP3::GetData(const OutputType P) {
    if(OutputType::A == P) return resize(reshape(get_current_acceleration()(u_dof), 2, m_node), 6, m_node);
    if(OutputType::V == P) return resize(reshape(get_current_velocity()(u_dof), 2, m_node), 6, m_node);
    if(OutputType::U == P) return resize(reshape(get_current_displacement()(u_dof), 2, m_node), 6, m_node);

    if(OutputType::DAMAGE == P) return get_current_displacement()(d_dof).t();

    vec t_stress;
    if(const auto t_data = m_material->record(P); !t_data.empty()) t_stress = t_data[0];
    return repmat(t_stress.resize(6), 1, m_node);
}

mat DCP3::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement()(u_dof), 2, m_node); }

#endif
