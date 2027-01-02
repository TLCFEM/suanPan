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

#include "C3D4.h"

#include <Domain/DomainBase.h>
#include <Element/ElementUtility.h>
#include <Element/Utility/MatrixModifier.hpp>
#include <Material/Material3D/Material3D.h>

C3D4::C3D4(const unsigned T, uvec&& N, const unsigned M, const bool F)
    : MaterialElement3D(T, c_node, c_dof, std::move(N), uvec{M}, F) {}

int C3D4::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    c_material = material_proto->unique_copy();

    mat ele_coor(c_node, c_node);
    ele_coor.col(0).fill(1.);
    ele_coor.cols(1, 3) = get_coordinate(3);

    access::rw(volume) = std::fabs(det(ele_coor)) / 6.;

    const mat inv_coor = inv(ele_coor);

    pn_pxyz = inv_coor.rows(1, 3);

    strain_mat.zeros(6, c_size);
    for(unsigned J{0}, K{0}, L{1}, M{2}; J < c_node; ++J, K += c_dof, L += c_dof, M += c_dof) {
        strain_mat(0, K) = strain_mat(3, L) = strain_mat(5, M) = pn_pxyz(0, J);
        strain_mat(3, K) = strain_mat(1, L) = strain_mat(4, M) = pn_pxyz(1, J);
        strain_mat(5, K) = strain_mat(4, L) = strain_mat(2, M) = pn_pxyz(2, J);
    }

    trial_stiffness = current_stiffness = initial_stiffness = volume * strain_mat.t() * c_material->get_initial_stiffness() * strain_mat;

    if(const auto t_density = c_material->get_density(); t_density > 0.) {
        initial_mass.zeros(c_size, c_size);
        const auto off_mass = .05 * t_density * volume;
        for(auto K = 0u; K < c_size; K += c_dof)
            for(auto L = 0u; L < c_size; L += c_dof)
                for(auto D = 0u; D < c_dof; ++D) initial_mass(K + D, L + D) = off_mass;
        initial_mass.diag().fill(2. * off_mass);
        ConstantMass(this);
    }

    body_force.zeros(c_size, c_dof);
    suanpan::body_force::assemble(body_force, mean(ele_coor) * inv_coor * volume, c_dof);

    return SUANPAN_SUCCESS;
}

int C3D4::update_status() {
    if(nlgeom) {
        trial_geometry.zeros(c_size, c_size);

        mat BN;
        const mat ele_disp = reshape(get_trial_displacement(), c_dof, c_node);
        if(c_material->update_trial_status(suanpan::element::form_green_strain<3>(BN, ele_disp, pn_pxyz)) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

        const auto& stress = c_material->get_trial_stress();
        suanpan::element::accumulate_geometric_stiffness<3>(trial_geometry, pn_pxyz, stress, volume);
        trial_stiffness = volume * BN.t() * c_material->get_trial_stiffness() * BN;
        trial_resistance = volume * BN.t() * stress;
    }
    else {
        if(c_material->update_trial_status(strain_mat * get_trial_displacement()) != SUANPAN_SUCCESS) return SUANPAN_FAIL;
        trial_stiffness = volume * strain_mat.t() * c_material->get_trial_stiffness() * strain_mat;
        trial_resistance = volume * strain_mat.t() * c_material->get_trial_stress();
    }

    return SUANPAN_SUCCESS;
}

int C3D4::commit_status() { return c_material->commit_status(); }

int C3D4::clear_status() { return c_material->clear_status(); }

int C3D4::reset_status() { return c_material->reset_status(); }

std::vector<vec> C3D4::record(const OutputType P) const { return c_material->record(P); }

void C3D4::print() {
    suanpan_info("C3D4 element connects:", node_encoding);
    if(!is_initialized()) return;
    suanpan_info("Material:\n");
    c_material->print();
    suanpan_info("Strain:", c_material->get_current_strain());
    suanpan_info("Stress:", c_material->get_current_stress());
}

#ifdef SUANPAN_VTK
#include <vtkTetra.h>

vtkSmartPointer<vtkCell> C3D4::GetCell() const { return vtkSmartPointer<vtkTetra>::New(); }

mat C3D4::GetData(const OutputType P) {
    if(OutputType::A == P) return reshape(get_current_acceleration(), c_dof, c_node);
    if(OutputType::V == P) return reshape(get_current_velocity(), c_dof, c_node);
    if(OutputType::U == P) return reshape(get_current_displacement(), c_dof, c_node);

    vec data;
    if(const auto t_data = c_material->record(P); !t_data.empty()) data = t_data[0];
    return repmat(data.resize(6), 1, c_node);
}

mat C3D4::GetDeformation(const double amplifier) { return get_coordinate(3).t() + amplifier * reshape(get_current_displacement(), c_dof, c_node); }

#endif
