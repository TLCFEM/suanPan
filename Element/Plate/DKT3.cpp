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

#include "DKT3.h"

#include <Domain/DomainBase.h>
#include <Element/ElementUtility.h>
#include <Element/Utility/MatrixModifier.hpp>
#include <Material/Material.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

DKT3::IntegrationPoint::SectionIntegrationPoint::SectionIntegrationPoint(const double E, const double F, unique_ptr<Material>&& M)
    : eccentricity(E)
    , factor(F)
    , p_material(std::move(M)) {}

DKT3::IntegrationPoint::SectionIntegrationPoint::SectionIntegrationPoint(const SectionIntegrationPoint& old_obj)
    : eccentricity(old_obj.eccentricity)
    , factor(old_obj.factor)
    , p_material(old_obj.p_material->unique_copy()) {}

DKT3::IntegrationPoint::IntegrationPoint(vec&& C)
    : coor(std::move(C))
    , strain_mat(3, p_size, fill::zeros) {}

DKT3::DKT3(const unsigned T, uvec&& NT, const unsigned MT, const double TH, const unsigned IPN)
    : MaterialElement2D(T, p_node, p_dof, std::move(NT), uvec{MT}, false, {Node::DOF::U3, Node::DOF::UR1, Node::DOF::UR2})
    , thickness(TH)
    , num_section_ip(std::clamp(IPN, 2u, 20u)) {}

int DKT3::initialize(const shared_ptr<DomainBase>& D) {
    auto& mat_proto = D->get<Material>(material_tag(0));

    auto& ini_stiffness = mat_proto->get_initial_stiffness();

    const auto coor = get_coordinate(2);
    const auto ele_coor = suanpan::element::form_triangle_coordinate_matrix(coor);
    const auto [BX, BY] = suanpan::element::form_triangle_plate_interpolation(coor);

    const auto area = .5 * det(ele_coor(span(0, 2), span(0, 2)));

    const mat inv_coor = inv(ele_coor);

    const IntegrationPlan sec_plan(1, num_section_ip, IntegrationPlan::Type::GAUSS);

    initial_stiffness.zeros(p_size, p_size);

    const auto density = mat_proto->get_density();
    const auto rotary = density * thickness * thickness / 12.;
    const vec inertia{density, rotary, rotary};
    body_force.zeros(p_size, p_dof);
    if(density > 0.) initial_mass.zeros(p_size, p_size);

    int_pt.clear();
    const IntegrationPlan plan(2, 2, IntegrationPlan::Type::TRIANGLE);
    int_pt.reserve(plan.n_rows);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        const auto n = plan.coor(I);
        auto& c_pt = int_pt.emplace_back(trans(n * coor));
        const auto weight = thickness * area * plan.weight(I);
        auto& strain_mat = c_pt.strain_mat;

        const mat pn_pxy = suanpan::shape::triangle<Order::DER>(c_pt.coor) * inv_coor;
        strain_mat.row(0) = pn_pxy.row(0) * BX;
        strain_mat.row(1) = pn_pxy.row(1) * BY;
        strain_mat.row(2) = pn_pxy.row(0) * BY + pn_pxy.row(1) * BX;

        auto& c_ip = c_pt.sec_int_pt;
        c_ip.clear();
        c_ip.reserve(num_section_ip);
        for(unsigned J{0}; J < num_section_ip; ++J) {
            const auto t_eccentricity = .5 * sec_plan(J, 0) * thickness;
            c_ip.emplace_back(t_eccentricity, .5 * weight * sec_plan.weight(J), mat_proto->unique_copy());
            initial_stiffness += t_eccentricity * t_eccentricity * c_ip.back().factor * strain_mat.t() * ini_stiffness * strain_mat;
        }
        suanpan::body_force::assemble(body_force, weight * n, 1);
        if(density > 0.) suanpan::mass::assemble(initial_mass, n, weight * inertia, p_dof);
    }
    trial_stiffness = current_stiffness = initial_stiffness;

    if(density > 0.) ConstantMass(this);

    return SUANPAN_SUCCESS;
}

int DKT3::update_status() {
    const auto trial_disp = get_trial_displacement();

    trial_resistance.zeros(p_size);
    trial_stiffness.zeros(p_size, p_size);
    for(const auto& I : int_pt) {
        const vec p_strain = I.strain_mat * trial_disp;
        for(const auto& J : I.sec_int_pt) {
            if(J.p_material->update_trial_status(J.eccentricity * p_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;
            trial_stiffness += J.eccentricity * J.eccentricity * J.factor * I.strain_mat.t() * J.p_material->get_trial_stiffness() * I.strain_mat;
            trial_resistance += J.eccentricity * J.factor * I.strain_mat.t() * J.p_material->get_trial_stress();
        }
    }

    return SUANPAN_SUCCESS;
}

int DKT3::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.p_material->clear_status();
    return code;
}

int DKT3::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.p_material->commit_status();
    return code;
}

int DKT3::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.p_material->reset_status();
    return code;
}

std::vector<vec> DKT3::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) suanpan::append_to(data, J.p_material->record(P));
    return data;
}

void DKT3::print() {
    suanpan_info("A DKT triangular plate element connects:", node_encoding);
}

#ifdef SUANPAN_VTK
#include <vtkTriangle.h>

vtkSmartPointer<vtkCell> DKT3::GetCell() const { return vtkSmartPointer<vtkTriangle>::New(); }

mat DKT3::GetData(const OutputType P) {
    const auto remap = [&](vec&& in) {
        mat data(6, p_node, fill::zeros);
        data.rows(2, 4) = reshape(in, p_dof, p_node);
        return data;
    };

    if(OutputType::A == P) return remap(get_current_acceleration());
    if(OutputType::V == P) return remap(get_current_velocity());
    if(OutputType::U == P) return remap(get_current_displacement());

    running_stat_vec<vec> stats;
    for(const auto& I : int_pt)
        for(const auto& J : suanpan::middle(I.sec_int_pt).p_material->record(P)) stats(J);

    return repmat(stats.mean(), 1, p_node);
}

mat DKT3::GetDeformation(const double amplifier) { return join_cols(get_coordinate(2).t(), amplifier * reshape(get_current_displacement(), p_dof, p_node).eval().row(0)); }

#endif
