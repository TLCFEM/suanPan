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

#include "CP4I.h"

#include <Domain/DomainBase.h>
#include <Element/ElementUtility.h>
#include <Element/Utility/MatrixModifier.hpp>
#include <Material/Material2D/Material2D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

CP4I::IntegrationPoint::IntegrationPoint(vec&& C, const double W, unique_ptr<Material>&& M, mat&& P)
    : coor(std::move(C))
    , weight(W)
    , m_material(std::move(M))
    , pn_pxy(std::move(P))
    , B1(3, m_size, fill::zeros)
    , B2(3, 4, fill::zeros) {
    for(auto I = 0u, J = 0u, K = 1u; I < m_node; ++I, J += m_dof, K += m_dof) {
        B1(0, J) = B1(2, K) = pn_pxy(0, I);
        B1(2, J) = B1(1, K) = pn_pxy(1, I);
    }
}

void CP4I::stack_stiffness_incompatible(mat& K, const mat& D, const mat& N, const double F) {
    const auto& D11 = D(0, 0);
    const auto& D12 = D(0, 1);
    const auto& D13 = D(0, 2);
    const auto& D21 = D(1, 0);
    const auto& D22 = D(1, 1);
    const auto& D23 = D(1, 2);
    const auto& D31 = D(2, 0);
    const auto& D32 = D(2, 1);
    const auto& D33 = D(2, 2);

    const auto& NX = N(0, 0);
    const auto& NY = N(1, 3);

    const auto NXNX = F * NX * NX;
    const auto NXNY = F * NX * NY;
    const auto NYNY = F * NY * NY;

    K(0) += D11 * NXNX;
    K(1) += D31 * NXNX;
    K(2) += D31 * NXNY;
    K(3) += D21 * NXNY;
    K(4) += D13 * NXNX;
    K(5) += D33 * NXNX;
    K(6) += D33 * NXNY;
    K(7) += D23 * NXNY;
    K(8) += D13 * NXNY;
    K(9) += D33 * NXNY;
    K(10) += D33 * NYNY;
    K(11) += D23 * NYNY;
    K(12) += D12 * NXNY;
    K(13) += D32 * NXNY;
    K(14) += D32 * NYNY;
    K(15) += D22 * NYNY;
}

CP4I::CP4I(const unsigned T, uvec&& N, const unsigned M, const double TH)
    : MaterialElement2D(T, m_node, m_dof, std::move(N), uvec{M}, false, {Node::DOF::U1, Node::DOF::U2})
    , thickness(TH) {}

int CP4I::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    if(PlaneType::E == material_proto->get_plane_type()) suanpan::hacker(thickness) = 1.;

    auto& ini_stiffness = material_proto->get_initial_stiffness();

    const auto ele_coor = get_coordinate(2);

    const IntegrationPlan plan(2, 2, IntegrationPlan::Type::GAUSS);

    initial_stiffness.zeros(m_size, m_size);
    mat stiff_a(4, 4, fill::zeros), stiff_b(m_size, 4, fill::zeros);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        vec t_vec = plan.coor(I).t();
        const auto pn = compute_shape_function(t_vec, Order::DER);
        const mat jacob = pn * ele_coor;
        auto& c_pt = int_pt.emplace_back(std::move(t_vec), plan.weight(I) * det(jacob) * thickness, material_proto->unique_copy(), solve(jacob, pn));

        const vec pbn_pxy = solve(jacob, -2. * c_pt.coor);
        c_pt.B2(0, 0) = c_pt.B2(2, 1) = pbn_pxy(0);
        c_pt.B2(1, 3) = c_pt.B2(2, 2) = pbn_pxy(1);

        suanpan::element::accumulate_quad_stiffness(initial_stiffness, ini_stiffness, c_pt.B1, c_pt.weight);
        stack_stiffness_incompatible(stiff_a, ini_stiffness, c_pt.B2, c_pt.weight);
        stiff_b += c_pt.B1.t() * ini_stiffness * c_pt.B2 * c_pt.weight;
    }
    initial_stiffness -= stiff_b * solve(stiff_a, stiff_b.t());
    trial_stiffness = current_stiffness = initial_stiffness;

    if(const auto t_density = material_proto->get_density(); t_density > 0.) {
        initial_mass.zeros(m_size, m_size);
        for(const auto& I : int_pt) suanpan::mass::assemble(initial_mass, compute_shape_function(I.coor, Order::FUN), t_density * I.weight, m_dof);
        ConstantMass(this);
    }

    return SUANPAN_SUCCESS;
}

int CP4I::update_status() {
    const auto t_disp = get_trial_displacement();

    trial_stiffness.zeros(m_size, m_size);
    trial_resistance.zeros(m_size);
    mat stiff_a(4, 4, fill::zeros), stiff_b(m_size, 4, fill::zeros);
    vec resistance_a(4, fill::zeros);

    for(const auto& I : int_pt) {
        vec t_strain(3, fill::zeros);
        for(unsigned J{0}, K{0}, L{1}; J < m_node; ++J, K += m_dof, L += m_dof) {
            t_strain(0) += t_disp(K) * I.pn_pxy(0, J);
            t_strain(1) += t_disp(L) * I.pn_pxy(1, J);
            t_strain(2) += t_disp(K) * I.pn_pxy(1, J) + t_disp(L) * I.pn_pxy(0, J);
        }

        if(I.m_material->update_trial_status(t_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

        suanpan::element::accumulate_quad_stiffness(trial_stiffness, I.m_material->get_trial_stiffness(), I.B1, I.weight);
        trial_resistance += I.weight * I.B1.t() * I.m_material->get_trial_stress();
        stack_stiffness_incompatible(stiff_a, I.m_material->get_trial_stiffness(), I.B2, I.weight);
        stiff_b += I.B1.t() * I.m_material->get_trial_stiffness() * I.B2 * I.weight;
        resistance_a += I.weight * I.B2.t() * I.m_material->get_trial_stress();
    }
    trial_stiffness -= stiff_b * solve(stiff_a, stiff_b.t());
    trial_resistance -= stiff_b * solve(stiff_a, resistance_a);

    return SUANPAN_SUCCESS;
}

int CP4I::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->commit_status();
    return code;
}

int CP4I::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->clear_status();
    return code;
}

int CP4I::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->reset_status();
    return code;
}

mat CP4I::compute_shape_function(const mat& coordinate, const Order order) const { return suanpan::shape::quad(coordinate, order, m_node); }

std::vector<vec> CP4I::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt) suanpan::append_to(data, I.m_material->record(P));
    return data;
}

void CP4I::print() {
    suanpan_info("A four-node membrane element (CP4I).\n");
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

vtkSmartPointer<vtkCell> CP4I::GetCell() const { return vtkSmartPointer<vtkQuad>::New(); }

mat CP4I::GetData(const OutputType P) {
    if(OutputType::A == P) return reshape(get_current_acceleration(), m_dof, m_node);
    if(OutputType::V == P) return reshape(get_current_velocity(), m_dof, m_node);
    if(OutputType::U == P) return reshape(get_current_displacement(), m_dof, m_node);

    mat A(static_cast<uword>(int_pt.size()), 4);
    mat B(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        if(auto C = int_pt[I].m_material->record(P); !C.empty()) B.col(I) = C[0].resize(6);
        A.row(I) = suanpan::interpolation::linear(int_pt[I].coor);
    }

    mat data(m_node, 4);

    data.row(0) = suanpan::interpolation::linear(-1., -1.);
    data.row(1) = suanpan::interpolation::linear(1., -1.);
    data.row(2) = suanpan::interpolation::linear(1., 1.);
    data.row(3) = suanpan::interpolation::linear(-1., 1.);

    return (data * solve(A, B.t())).t();
}

mat CP4I::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement(), m_dof, m_node); }

#endif
