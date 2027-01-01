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

#include "DKTS3.h"

#include <Domain/DomainBase.h>
#include <Element/ElementUtility.h>
#include <Element/Plate/DKT3.h>
#include <Element/Utility/MatrixModifier.hpp>
#include <Material/Material.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

DKTS3::IntegrationPoint::SectionIntegrationPoint::SectionIntegrationPoint(const double E, const double F, unique_ptr<Material>&& M)
    : eccentricity(E)
    , factor(F)
    , s_material(std::move(M)) {}

DKTS3::IntegrationPoint::SectionIntegrationPoint::SectionIntegrationPoint(const SectionIntegrationPoint& old_obj)
    : eccentricity(old_obj.eccentricity)
    , factor(old_obj.factor)
    , s_material(old_obj.s_material == nullptr ? nullptr : old_obj.s_material->unique_copy()) {}

DKTS3::IntegrationPoint::IntegrationPoint(vec&& C)
    : coor(std::move(C))
    , BM(3, s_size / 2, fill::zeros)
    , BP(3, s_size / 2, fill::zeros) {}

DKTS3::DKTS3(const unsigned T, uvec&& N, const unsigned M, const double TH, const unsigned IP, const bool NL)
    : ShellBase(T, s_node, s_dof, std::move(N), uvec{M}, NL, {Node::DOF::U1, Node::DOF::U2, Node::DOF::U3, Node::DOF::UR1, Node::DOF::UR2, Node::DOF::UR3})
    , thickness(TH)
    , num_ip(std::clamp(IP, 2u, 20u)) {}

int DKTS3::initialize(const shared_ptr<DomainBase>& D) {
    auto& mat_proto = D->get<Material>(material_tag(0));

    auto& mat_stiff = mat_proto->get_initial_stiffness();

    direction_cosine(); // compute transformation matrix between global and local

    const auto coor = get_local_coordinate();
    const auto ele_coor = suanpan::element::form_triangle_coordinate_matrix(coor);
    const auto [BMX, BMY] = suanpan::element::form_triangle_membrane_interpolation(coor);
    const auto [BPX, BPY] = suanpan::element::form_triangle_plate_interpolation(coor);

    const auto area = .5 * det(ele_coor(span(0, 2), span(0, 2)));

    const mat inv_coor = inv(ele_coor);

    // along thickness
    const IntegrationPlan t_plan(1, num_ip, IntegrationPlan::Type::GAUSS);

    mat99 m_stiffness(fill::zeros), p_stiffness(fill::zeros), mp_stiffness(fill::zeros), pm_stiffness(fill::zeros);

    int_pt.clear();
    int_pt.reserve(3);
    for(unsigned I{0}; I < 3; ++I) {
        auto& m_ip = int_pt.emplace_back(vec{ele_coor(I + 3u, 1), ele_coor(I + 3u, 2)});

        const mat pn_pxy = suanpan::shape::triangle<Order::DER>(m_ip.coor) * inv_coor;
        m_ip.BM.row(0) = pn_pxy.row(0) * BMX;
        m_ip.BM.row(1) = pn_pxy.row(1) * BMY;
        m_ip.BM.row(2) = pn_pxy.row(0) * BMY + pn_pxy.row(1) * BMX;
        m_ip.BP.row(0) = pn_pxy.row(0) * BPX;
        m_ip.BP.row(1) = pn_pxy.row(1) * BPY;
        m_ip.BP.row(2) = pn_pxy.row(0) * BPY + pn_pxy.row(1) * BPX;

        auto& s_ip = m_ip.sec_int_pt;
        s_ip.clear();
        s_ip.reserve(t_plan.n_rows);
        for(unsigned J{0}; J < t_plan.n_rows; ++J) {
            const auto t_eccentricity = .5 * t_plan(J, 0) * thickness;
            s_ip.emplace_back(t_eccentricity, thickness * t_plan.weight(J) * area / 6., mat_proto->unique_copy());
            m_stiffness += m_ip.BM.t() * mat_stiff * m_ip.BM * s_ip.back().factor;
            p_stiffness += m_ip.BP.t() * mat_stiff * m_ip.BP * s_ip.back().factor * t_eccentricity * t_eccentricity;
            mp_stiffness += m_ip.BM.t() * mat_stiff * m_ip.BP * s_ip.back().factor * t_eccentricity;
            pm_stiffness += m_ip.BP.t() * mat_stiff * m_ip.BM * s_ip.back().factor * t_eccentricity;
        }
    }

    trial_stiffness = current_stiffness = initial_stiffness = transform_from_local_to_global(reshuffle(m_stiffness, p_stiffness, mp_stiffness, pm_stiffness));

    const IntegrationPlan plate_mass_plan(2, 3, IntegrationPlan::Type::TRIANGLE);
    const IntegrationPlan membrane_mass_plan(2, 4, IntegrationPlan::Type::TRIANGLE);

    if(const auto density = mat_proto->get_density(); density > 0.) {
        const auto mass_per_area = density * thickness;
        const auto rotary_inertia = mass_per_area * thickness * thickness / 12.;

        mat membrane_mass(9, 9, fill::zeros), plate_mass(9, 9, fill::zeros);

        for(unsigned I{0}; I < membrane_mass_plan.n_rows; ++I) {
            const vec int_coor = trans(membrane_mass_plan.coor(I) * coor);
            const rowvec n = suanpan::shape::triangle<Order::FUN>(int_coor) * inv_coor;
            const mat n_outer = n.t() * n;
            membrane_mass += mass_per_area * area * membrane_mass_plan.weight(I) * (BMX.t() * n_outer * BMX + BMY.t() * n_outer * BMY);
        }

        const vec plate_inertia{mass_per_area, rotary_inertia, rotary_inertia};
        for(unsigned I{0}; I < plate_mass_plan.n_rows; ++I) suanpan::mass::assemble(plate_mass, plate_mass_plan.coor(I), area * plate_mass_plan.weight(I) * plate_inertia, 3);

        const mat zero_mass(9, 9, fill::zeros);
        transform_from_local_to_global(initial_mass = reshuffle(membrane_mass, plate_mass, zero_mass, zero_mass));
        ConstantMass(this);
    }

    body_force.zeros(s_size, s_dof);
    for(unsigned I{0}; I < membrane_mass_plan.n_rows; ++I) {
        const vec int_coor = trans(membrane_mass_plan.coor(I) * coor);
        const rowvec n = suanpan::shape::triangle<Order::FUN>(int_coor) * inv_coor;
        const rowvec interp_x = n * BMX, interp_y = n * BMY;
        const auto weight = thickness * area * membrane_mass_plan.weight(I);
        for(unsigned J{0}; J < s_node; ++J)
            for(unsigned K{0}; K < 3; ++K) {
                body_force(J * s_dof + m_dof(K), 0) += weight * interp_x(3 * J + K);
                body_force(J * s_dof + m_dof(K), 1) += weight * interp_y(3 * J + K);
            }
    }
    for(unsigned I{0}; I < plate_mass_plan.n_rows; ++I) {
        const auto n = plate_mass_plan.coor(I);
        const auto weight = thickness * area * plate_mass_plan.weight(I);
        for(unsigned J{0}; J < s_node; ++J) body_force(J * s_dof + p_dof(0), 2) += weight * n(J);
    }
    transform_body_force_from_local_to_global(body_force);

    return SUANPAN_SUCCESS;
}

int DKTS3::update_status() {
    direction_cosine();

    // separate displacement vector
    const auto g_disp = get_trial_displacement();
    const auto t_disp = transform_from_global_to_local(g_disp);
    vec9 m_disp, p_disp;
    for(unsigned I{0}, J{0}; I < s_size; I += s_dof, J += 3) {
        const span t_span(J, J + 2u);
        m_disp(t_span) = t_disp(I + m_dof);
        p_disp(t_span) = t_disp(I + p_dof);
    }

    mat33 t_stiffness;
    mat99 m_stiffness(fill::zeros), p_stiffness(fill::zeros), mp_stiffness(fill::zeros), pm_stiffness(fill::zeros);
    vec3 t_stress;
    vec9 m_resistance(fill::zeros), p_resistance(fill::zeros);

    for(const auto& I : int_pt) {
        const vec m_strain = I.BM * m_disp, p_strain = I.BP * p_disp;

        for(const auto& J : I.sec_int_pt)
            if(J.s_material->update_trial_status(m_strain + J.eccentricity * p_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

        t_stress.zeros();
        t_stiffness.zeros();
        for(const auto& J : I.sec_int_pt) {
            t_stress += J.factor * J.s_material->get_trial_stress();
            t_stiffness += J.factor * J.s_material->get_trial_stiffness();
        }
        m_resistance += I.BM.t() * t_stress;
        m_stiffness += I.BM.t() * t_stiffness * I.BM;

        t_stress.zeros();
        t_stiffness.zeros();
        for(const auto& J : I.sec_int_pt) {
            t_stress += J.factor * J.eccentricity * J.s_material->get_trial_stress();
            t_stiffness += J.factor * J.eccentricity * J.eccentricity * J.s_material->get_trial_stiffness();
        }
        p_resistance += I.BP.t() * t_stress;
        p_stiffness += I.BP.t() * t_stiffness * I.BP;

        t_stiffness.zeros();
        for(const auto& J : I.sec_int_pt) t_stiffness += J.factor * J.eccentricity * J.s_material->get_trial_stiffness();
        mp_stiffness += I.BM.t() * t_stiffness * I.BP;
        pm_stiffness += I.BP.t() * t_stiffness * I.BM;
    }

    trial_resistance = reshuffle(m_resistance, p_resistance);
    trial_stiffness = reshuffle(m_stiffness, p_stiffness, mp_stiffness, pm_stiffness);

    if(is_nlgeom()) trial_geometry = transform_to_global_geometry(trial_stiffness, trial_resistance, g_disp);

    transform_from_local_to_global(trial_resistance);
    transform_from_local_to_global(trial_stiffness);

    return SUANPAN_SUCCESS;
}

int DKTS3::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.s_material->commit_status();
    return code;
}

int DKTS3::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.s_material->clear_status();
    return code;
}

int DKTS3::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.s_material->reset_status();
    return code;
}

std::vector<vec> DKTS3::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) suanpan::append_to(data, J.s_material->record(P));
    return data;
}

void DKTS3::print() {
    suanpan_info("A three-node planar shell element using CST for membrane action and DKT3 for plate action.\n");
}

#ifdef SUANPAN_VTK
#include <vtkTriangle.h>

vtkSmartPointer<vtkCell> DKTS3::GetCell() const { return vtkSmartPointer<vtkTriangle>::New(); }

mat DKTS3::GetData(const OutputType P) {
    if(OutputType::A == P) return reshape(get_current_acceleration(), s_dof, s_node);
    if(OutputType::V == P) return reshape(get_current_velocity(), s_dof, s_node);
    if(OutputType::U == P) return reshape(get_current_displacement(), s_dof, s_node);

    running_stat_vec<vec> stats;
    for(const auto& I : int_pt)
        for(const auto& J : suanpan::middle(I.sec_int_pt).s_material->record(P)) stats(J);

    return repmat(stats.mean(), 1, s_node);
}

mat DKTS3::GetDeformation(const double amplifier) { return get_coordinate(3).t() + amplifier * reshape(get_current_displacement(), s_dof, s_node).eval().head_rows(3); }

#endif
