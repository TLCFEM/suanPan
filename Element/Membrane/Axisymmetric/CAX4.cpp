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

#include "CAX4.h"

#include <Domain/DomainBase.h>
#include <Material/Material2D/Material2D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

CAX4::IntegrationPoint::IntegrationPoint(vec&& C, const double W, unique_ptr<Material>&& M)
    : coor(std::move(C))
    , weight(W)
    , m_material(std::move(M))
    , strain_mat(4, m_size, fill::zeros) {}

vec CAX4::isoparametric_mapping(const vec& in) {
    vec out(4);

    out(0) = .25 * (in(0) + in(1) + in(2) + in(3));
    out(1) = .25 * (in(1) + in(2) - in(3) - in(0));
    out(2) = .25 * (in(2) + in(3) - in(0) - in(1));
    out(3) = .25 * (in(0) + in(2) - in(1) - in(3));

    return out;
}

CAX4::CAX4(const unsigned T, uvec&& N, const unsigned M, const bool F)
    : MaterialElement2D(T, m_node, m_dof, std::move(N), uvec{M}, F, {Node::DOF::RADIAL, Node::DOF::AXIAL}) {}

int CAX4::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    if(PlaneType::A != material_proto->get_plane_type()) {
        suanpan_warning("Element {} is assigned with an inconsistent material.\n", get_tag());
        return SUANPAN_FAIL;
    }

    const auto ele_coor = get_coordinate(2);
    const auto iso_mapping = isoparametric_mapping(ele_coor.col(0));

    auto& ini_stiffness = material_proto->get_initial_stiffness();

    const IntegrationPlan plan(2, 2, IntegrationPlan::Type::GAUSS);

    initial_stiffness.zeros(m_size, m_size);
    body_force.zeros(m_size, m_dof);

    const auto compute_gx = [&](const vec& t_vec) { return dot(vec{1., t_vec(0), t_vec(1), t_vec(0) * t_vec(1)}, iso_mapping); };

    int_pt.clear();
    int_pt.reserve(plan.n_rows);
    for(auto I{0u}; I < plan.n_rows; ++I) {
        vec t_vec{plan(I, 0), plan(I, 1)};
        auto n = suanpan::shape::quad(t_vec, 0);
        const auto pn = suanpan::shape::quad(t_vec, 1);
        const mat jacob = pn * ele_coor;
        const mat pn_pxy = solve(jacob, pn);
        const auto gx = compute_gx(t_vec);
        auto& c_pt = int_pt.emplace_back(std::move(t_vec), datum::tau * gx * plan.weight(I) * det(jacob), material_proto->unique_copy());

        for(auto J{0u}, K{0u}, L{1u}; J < m_node; ++J, K += m_dof, L += m_dof) {
            c_pt.strain_mat(0, K) = c_pt.strain_mat(3, L) = pn_pxy(0, J);
            c_pt.strain_mat(3, K) = c_pt.strain_mat(1, L) = pn_pxy(1, J);
            c_pt.strain_mat(2, K) = n(J) / gx;
        }
        initial_stiffness += c_pt.weight * c_pt.strain_mat.t() * ini_stiffness * c_pt.strain_mat;

        n *= c_pt.weight;
        for(auto J{0u}, L{0u}; J < m_node; ++J, L += m_dof)
            for(uword K{0}; K < static_cast<uword>(m_dof); ++K) body_force(L + K, K) += n(J);
    }
    trial_stiffness = current_stiffness = initial_stiffness;

    if(const auto density = material_proto->get_density(); density > 0.) {
        const IntegrationPlan mass_plan(2, 3, IntegrationPlan::Type::GAUSS);

        initial_mass.zeros(m_size, m_size);
        for(unsigned I{0}; I < mass_plan.n_rows; ++I) {
            const vec t_vec{mass_plan(I, 0), mass_plan(I, 1)};
            const auto n = suanpan::shape::quad(t_vec, 0);
            const auto factor = density * datum::tau * compute_gx(t_vec) * det(suanpan::shape::quad(t_vec, 1) * ele_coor) * mass_plan.weight(I);

            for(unsigned J{0}, L{0}; J < m_node; ++J, L += m_dof)
                for(unsigned K{0}, M{0}; K < m_node; ++K, M += m_dof) {
                    const auto contribution = factor * n(J) * n(K);
                    for(uword N{0}; N < static_cast<uword>(m_dof); ++N) initial_mass(L + N, M + N) += contribution;
                }
        }
        ConstantMass(this);
    }

    return SUANPAN_SUCCESS;
}

int CAX4::update_status() {
    const auto t_disp = get_trial_displacement();

    trial_stiffness.zeros(m_size, m_size);
    trial_resistance.zeros(m_size);

    for(const auto& I : int_pt) {
        vec t_strain(4, fill::zeros);
        for(unsigned J{0}, K{1}; J < m_size; J += m_dof, K += m_dof) {
            t_strain(0) += t_disp(J) * I.strain_mat(0, J);
            t_strain(1) += t_disp(K) * I.strain_mat(3, J);
            t_strain(2) += t_disp(J) * I.strain_mat(2, J);
            t_strain(3) += t_disp(J) * I.strain_mat(3, J) + t_disp(K) * I.strain_mat(0, J);
        }

        if(I.m_material->update_trial_status(t_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

        trial_stiffness += I.weight * I.strain_mat.t() * I.m_material->get_trial_stiffness() * I.strain_mat;
        trial_resistance += I.weight * I.strain_mat.t() * I.m_material->get_trial_stress();
    }

    return SUANPAN_SUCCESS;
}

int CAX4::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->commit_status();
    return code;
}

int CAX4::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->clear_status();
    return code;
}

int CAX4::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->reset_status();
    return code;
}

std::vector<vec> CAX4::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt) suanpan::append_to(data, I.m_material->record(P));
    return data;
}

void CAX4::print() {
    suanpan_info("A four-node axisymmteric element (CAX4){}.\n", nlgeom ? " with nonlinear geometry (TL formulation)" : "");
    suanpan_info("The nodes connected are:", node_encoding);
    if(!is_initialized()) return;
    suanpan_info("Material:\n");
    for(size_t I = 0; I < int_pt.size(); ++I) {
        suanpan_info("IP {}:\t", I + 1);
        suanpan_info(int_pt[I].coor);
        int_pt[I].m_material->print();
    }
}

#ifdef SUANPAN_VTK
#include <vtkQuad.h>

vtkSmartPointer<vtkCell> CAX4::GetCell() const { return vtkSmartPointer<vtkQuad>::New(); }

mat CAX4::GetData(const OutputType P) {
    if(OutputType::A == P) return reshape(get_current_acceleration(), m_dof, m_node);
    if(OutputType::V == P) return reshape(get_current_velocity(), m_dof, m_node);
    if(OutputType::U == P) return reshape(get_current_displacement(), m_dof, m_node);

    mat int_coor(static_cast<uword>(int_pt.size()), 2);
    mat int_data(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        if(auto C = int_pt[I].m_material->record(P); !C.empty()) int_data.col(I) = C[0].resize(6);
        int_coor.row(I) = int_pt[I].coor.t();
    }

    return suanpan::extrapolation::quad(int_coor, int_data, m_node, 1);
}

mat CAX4::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement(), m_dof, m_node); }

#endif
