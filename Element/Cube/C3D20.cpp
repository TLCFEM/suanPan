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

#include "C3D20.h"

#include <Domain/DomainBase.h>
#include <Element/ElementUtility.h>
#include <Element/Utility/IntegrationPoint.h>
#include <Element/Utility/MatrixModifier.hpp>
#include <Material/Material3D/Material3D.h>

C3D20::IntegrationPoint::IntegrationPoint(vec&& C, const double W, unique_ptr<Material>&& M, mat&& P)
    : coor(std::move(C))
    , weight(W)
    , c_material(std::move(M))
    , pn_pxyz(std::move(P))
    , strain_mat(suanpan::element::form_solid_b_matrix(pn_pxyz)) {}

C3D20::C3D20(const unsigned T, uvec&& N, const unsigned M, const bool R, const bool F)
    : MaterialElement3D(T, c_node, c_dof, std::move(N), uvec{M}, F)
    , reduced_scheme(R) {}

int C3D20::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    const auto ele_coor = get_coordinate(c_dof);

    auto& ini_stiffness = material_proto->get_initial_stiffness();

    const IntegrationPlan plan(3, 3, reduced_scheme ? IntegrationPlan::Type::IRONS : IntegrationPlan::Type::GAUSS);

    initial_stiffness.zeros(c_size, c_size);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        vec t_vec = plan.coor(I).t();
        const auto pn = compute_shape_function(t_vec, Order::DER);
        const mat jacob = pn * ele_coor;
        const auto& c_pt = int_pt.emplace_back(std::move(t_vec), plan.weight(I) * det(jacob), material_proto->unique_copy(), solve(jacob, pn));

        initial_stiffness += c_pt.weight * c_pt.strain_mat.t() * ini_stiffness * c_pt.strain_mat;
    }
    trial_stiffness = current_stiffness = initial_stiffness;

    const auto density = material_proto->get_density();
    suanpan::element::assemble_mass_and_body_force<3, 3>(initial_mass, body_force, ele_coor, int_pt, density);
    if(density > 0.) ConstantMass(this);

    return SUANPAN_SUCCESS;
}

int C3D20::update_status() {
    const auto t_disp = get_trial_displacement();

    trial_stiffness.zeros(c_size, c_size);
    trial_resistance.zeros(c_size);

    if(nlgeom) {
        trial_geometry.zeros(c_size, c_size);

        mat BN;
        const mat ele_disp = reshape(t_disp, c_dof, c_node);
        for(const auto& I : int_pt) {
            if(I.c_material->update_trial_status(suanpan::element::form_green_strain<3>(BN, ele_disp, I.pn_pxyz)) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

            const auto& stress = I.c_material->get_trial_stress();
            suanpan::element::accumulate_geometric_stiffness<3>(trial_geometry, I.pn_pxyz, stress, I.weight);
            trial_stiffness += I.weight * BN.t() * I.c_material->get_trial_stiffness() * BN;
            trial_resistance += I.weight * BN.t() * stress;
        }
    }
    else
        for(const auto& I : int_pt) {
            if(I.c_material->update_trial_status(I.strain_mat * t_disp) != SUANPAN_SUCCESS) return SUANPAN_FAIL;
            trial_stiffness += I.weight * I.strain_mat.t() * I.c_material->get_trial_stiffness() * I.strain_mat;
            trial_resistance += I.weight * I.strain_mat.t() * I.c_material->get_trial_stress();
        }

    return SUANPAN_SUCCESS;
}

int C3D20::commit_status() { return suanpan::element::commit(int_pt, &IntegrationPoint::c_material); }

int C3D20::clear_status() { return suanpan::element::clear(int_pt, &IntegrationPoint::c_material); }

int C3D20::reset_status() { return suanpan::element::reset(int_pt, &IntegrationPoint::c_material); }

mat C3D20::compute_shape_function(const mat& coordinate, const Order order) const { return suanpan::shape::cube(coordinate, order, c_node); }

std::vector<vec> C3D20::record(const OutputType P) const { return suanpan::element::record(int_pt, &IntegrationPoint::c_material, P); }

void C3D20::print() {
    suanpan_info("A C3D20 element{}{}.\n", reduced_scheme ? " reduced fourteen-point Irons integration" : " full twenty-seven-point Gauss integration", nlgeom ? " nonlinear geometry" : "");
    suanpan_info("The element connects nodes:", node_encoding);
    if(!is_initialized()) return;
    suanpan_info("Material:\n");
    for(const auto& t_pt : int_pt) {
        t_pt.c_material->print();
        suanpan_info("Strain:", t_pt.c_material->get_current_strain());
        suanpan_info("Stress:", t_pt.c_material->get_current_stress());
    }
}

#ifdef SUANPAN_VTK
#include <vtkQuadraticHexahedron.h>

vtkSmartPointer<vtkCell> C3D20::GetCell() const { return vtkSmartPointer<vtkQuadraticHexahedron>::New(); }

mat C3D20::GetData(const OutputType P) {
    if(OutputType::A == P) return reshape(get_current_acceleration(), c_dof, c_node);
    if(OutputType::V == P) return reshape(get_current_velocity(), c_dof, c_node);
    if(OutputType::U == P) return reshape(get_current_displacement(), c_dof, c_node);

    mat int_coor(static_cast<uword>(int_pt.size()), 3);
    mat int_data(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        if(auto C = int_pt[I].c_material->record(P); !C.empty()) int_data.col(I) = C[0].resize(6);
        int_coor.row(I) = int_pt[I].coor.t();
    }

    return suanpan::extrapolation::hex<20>(int_coor, int_data);
}

mat C3D20::GetDeformation(const double amplifier) { return get_coordinate(3).t() + amplifier * reshape(get_current_displacement(), c_dof, c_node); }

#endif
