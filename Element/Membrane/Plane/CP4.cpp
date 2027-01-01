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

#include "CP4.h"

#include <Domain/DomainBase.h>
#include <Element/ElementUtility.h>
#include <Element/Utility/MatrixModifier.hpp>
#include <Material/Material2D/Material2D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>
#include <Toolbox/tensor.h>

const vec CP4::h_mode{1., -1., 1., -1.};

CP4::IntegrationPoint::IntegrationPoint(vec&& C, const double W, unique_ptr<Material>&& M, mat&& P)
    : coor(std::move(C))
    , weight(W)
    , m_material(std::move(M))
    , pn_pxy(std::move(P))
    , strain_mat(3, m_size) {
    for(auto I = 0u, J = 0u, K = 1u; I < m_node; ++I, J += m_dof, K += m_dof) {
        strain_mat(0, J) = strain_mat(2, K) = pn_pxy(0, I);
        strain_mat(2, J) = strain_mat(1, K) = pn_pxy(1, I);
    }
}

CP4::CP4(const unsigned T, uvec&& N, const unsigned M, const double TH, const double HM, const bool R, const bool F)
    : MaterialElement2D(T, m_node, m_dof, std::move(N), uvec{M}, F, {Node::DOF::U1, Node::DOF::U2})
    , thickness(TH)
    , penalty(std::fabs(HM))
    , reduced_scheme(R) {}

int CP4::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    if(PlaneType::E == material_proto->get_plane_type()) suanpan::hacker(thickness) = 1.;

    const auto ele_coor = get_coordinate(2);

    access::rw(characteristic_length) = sqrt(suanpan::geometry::shoelace(ele_coor));

    if(reduced_scheme) {
        // https://doi.org/10.1016/0045-7825(84)90067-7
        vec b1(4), b2(4);
        b1(2) = -(b1(0) = ele_coor(1, 1) - ele_coor(3, 1));
        b1(3) = -(b1(1) = ele_coor(2, 1) - ele_coor(0, 1));
        b2(2) = -(b2(0) = ele_coor(3, 0) - ele_coor(1, 0));
        b2(3) = -(b2(1) = ele_coor(0, 0) - ele_coor(2, 0));
        const auto double_area = b2(3) * b1(2) + b2(2) * b1(1);
        b1 /= double_area;
        b2 /= double_area;
        const vec gamma = h_mode - dot(h_mode, ele_coor.col(0)) * b1 - dot(h_mode, ele_coor.col(1)) * b2;
        const mat t_hourglass = gamma * gamma.t();
        hourglass.zeros(m_size, m_size);
        for(auto I = 0u, K = 0u, M = 1u; I < m_node; ++I, K += m_dof, M += m_dof)
            for(auto J = 0u, L = 0u, N = 1u; J < m_node; ++J, L += m_dof, N += m_dof) hourglass(M, N) = hourglass(K, L) = t_hourglass(I, J);
        hourglass *= thickness * 2. / double_area * penalty;
    }

    auto& ini_stiffness = material_proto->get_initial_stiffness();

    const IntegrationPlan plan(2, reduced_scheme ? 1 : 2, IntegrationPlan::Type::GAUSS);

    initial_stiffness.zeros(m_size, m_size);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);
    for(auto I = 0u; I < plan.n_rows; ++I) {
        vec t_vec = plan.coor(I).t();
        const auto pn = compute_shape_function(t_vec, Order::DER);
        const mat jacob = pn * ele_coor;
        const auto& c_pt = int_pt.emplace_back(std::move(t_vec), plan.weight(I) * det(jacob), material_proto->unique_copy(), solve(jacob, pn));

        initial_stiffness += c_pt.weight * thickness * c_pt.strain_mat.t() * ini_stiffness * c_pt.strain_mat;
    }
    if(reduced_scheme) initial_stiffness += hourglass;
    trial_stiffness = current_stiffness = initial_stiffness;

    if(const auto t_density = material_proto->get_density(); t_density > 0.) {
        initial_mass.zeros(m_size, m_size);
        for(const auto& I : int_pt) suanpan::mass::assemble(initial_mass, compute_shape_function(I.coor, Order::FUN), t_density * I.weight * thickness, m_dof);
        ConstantMass(this);
    }

    body_force.zeros(m_size, m_dof);
    for(const auto& I : int_pt) suanpan::body_force::assemble(body_force, I.weight * thickness * compute_shape_function(I.coor, Order::FUN), m_dof);

    return SUANPAN_SUCCESS;
}

int CP4::update_status() {
    const auto t_disp = get_trial_displacement();

    trial_stiffness.zeros(m_size, m_size);
    trial_resistance.zeros(m_size);

    if(nlgeom) {
        trial_geometry.zeros(m_size, m_size);

        const mat ele_disp = reshape(t_disp, m_dof, m_node);

        mat BN(3, m_size);
        for(const auto& I : int_pt) {
            const mat gradient = ele_disp * I.pn_pxy.t() + eye(m_dof, m_dof);
            for(unsigned J{0}, K{0}, L{1}; J < m_node; ++J, K += m_dof, L += m_dof) {
                BN(0, K) = I.pn_pxy(0, J) * gradient(0, 0);
                BN(1, K) = I.pn_pxy(1, J) * gradient(0, 1);
                BN(0, L) = I.pn_pxy(0, J) * gradient(1, 0);
                BN(1, L) = I.pn_pxy(1, J) * gradient(1, 1);
                BN(2, K) = I.pn_pxy(0, J) * gradient(0, 1) + I.pn_pxy(1, J) * gradient(0, 0);
                BN(2, L) = I.pn_pxy(0, J) * gradient(1, 1) + I.pn_pxy(1, J) * gradient(1, 0);
            }

            if(I.m_material->update_trial_status(suanpan::tensor::strain::to_voigt(suanpan::tensor::strain::to_green(gradient))) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

            const auto t_weight = I.weight * thickness;

            auto& t_stress = I.m_material->get_trial_stress();

            const auto sigma = suanpan::tensor::stress::to_tensor(t_stress);

            for(unsigned J{0}, L{0}, M{1}; J < m_node; ++J, L += m_dof, M += m_dof) {
                const vec t_vec = sigma * I.pn_pxy.col(J);
                auto t_factor = t_weight * dot(I.pn_pxy.col(J), t_vec);
                trial_geometry(L, L) += t_factor;
                trial_geometry(M, M) += t_factor;
                for(auto K = J + 1, N = L + m_dof, P = N + 1; K < m_node; ++K, N += m_dof, P += m_dof) {
                    t_factor = t_weight * dot(I.pn_pxy.col(K), t_vec);
                    trial_geometry(N, L) += t_factor;
                    trial_geometry(P, M) += t_factor;
                    trial_geometry(L, N) += t_factor;
                    trial_geometry(M, P) += t_factor;
                }
            }

            trial_stiffness += t_weight * BN.t() * I.m_material->get_trial_stiffness() * BN;
            trial_resistance += t_weight * BN.t() * t_stress;
        }
    }
    else
        for(const auto& I : int_pt) {
            vec t_strain(3, fill::zeros);
            for(unsigned J{0}, K{0}, L{1}; J < m_node; ++J, K += m_dof, L += m_dof) {
                t_strain(0) += t_disp(K) * I.pn_pxy(0, J);
                t_strain(1) += t_disp(L) * I.pn_pxy(1, J);
                t_strain(2) += t_disp(K) * I.pn_pxy(1, J) + t_disp(L) * I.pn_pxy(0, J);
            }

            if(I.m_material->update_trial_status(t_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

            const auto t_factor = I.weight * thickness;

            suanpan::element::accumulate_quad_stiffness(trial_stiffness, I.m_material->get_trial_stiffness(), I.strain_mat, t_factor);
            trial_resistance += t_factor * I.strain_mat.t() * I.m_material->get_trial_stress();
        }

    if(reduced_scheme) {
        trial_stiffness += hourglass;
        trial_resistance += hourglass * t_disp;
    }

    return SUANPAN_SUCCESS;
}

int CP4::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->commit_status();
    return code;
}

int CP4::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->clear_status();
    return code;
}

int CP4::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->reset_status();
    return code;
}

mat CP4::compute_shape_function(const mat& coordinate, const Order order) const { return suanpan::shape::quad(coordinate, order, m_node); }

std::vector<vec> CP4::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt) suanpan::append_to(data, I.m_material->record(P));
    return data;
}

void CP4::print() {
    suanpan_info("A four-node membrane element (CP4){}.\n", nlgeom ? " with nonlinear geometry (TL formulation)" : "");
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

vtkSmartPointer<vtkCell> CP4::GetCell() const { return vtkSmartPointer<vtkQuad>::New(); }

mat CP4::GetData(const OutputType P) {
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

mat CP4::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement(), m_dof, m_node); }

#endif
