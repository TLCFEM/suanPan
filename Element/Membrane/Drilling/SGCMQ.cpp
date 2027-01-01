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

#include "SGCMQ.h"

#include <Domain/DomainBase.h>
#include <Element/ElementUtility.h>
#include <Element/Utility/MatrixModifier.hpp>
#include <Material/Material2D/Material2D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

SGCMQ::IntegrationPoint::IntegrationPoint(vec&& C, const double F, unique_ptr<Material>&& M)
    : coor(std::move(C))
    , factor(F)
    , m_material(std::move(M)) {}

vec SGCMQ::form_diff_coor(const mat& ele_coor) const {
    vec diff_coor(8);

    diff_coor(0) = ele_coor(1, 1) - ele_coor(0, 1);
    diff_coor(1) = ele_coor(2, 1) - ele_coor(1, 1);
    diff_coor(2) = ele_coor(3, 1) - ele_coor(2, 1);
    diff_coor(3) = ele_coor(0, 1) - ele_coor(3, 1);
    diff_coor(4) = ele_coor(0, 0) - ele_coor(1, 0);
    diff_coor(5) = ele_coor(1, 0) - ele_coor(2, 0);
    diff_coor(6) = ele_coor(2, 0) - ele_coor(3, 0);
    diff_coor(7) = ele_coor(3, 0) - ele_coor(0, 0);

    if(objective_length > 0.)
        for(unsigned I{0}, J{4}; I < 4u; ++I, ++J) {
            const auto s = objective_length / std::hypot(diff_coor(I), diff_coor(J));
            diff_coor(I) *= s;
            diff_coor(J) *= s;
        }

    return diff_coor;
}

void SGCMQ::form_mass(const double t_density, const mat& ele_coor, const mat& diff_coor) {
    if(suanpan::approx_equal(t_density, 0.)) return;

    const IntegrationPlan plan(2, 3, IntegrationPlan::Type::GAUSS);

    initial_mass.zeros(m_size, m_size);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        const vec t_vec = plan.coor(I).t();
        const auto n = compute_shape_function(t_vec, Order::FUN);
        const mat jacob = compute_shape_function(t_vec, Order::DER) * ele_coor;

        mat n_int = suanpan::element::form_drilling_shape_function(t_vec, diff_coor);
        for(auto J{0u}, K{0u}, L{1u}; J < m_node; ++J, K += m_dof, L += m_dof) n_int(0, K) = n_int(1, L) = n(J);

        initial_mass += t_density * thickness * plan.weight(I) * det(jacob) * n_int.t() * n_int;
    }

    ConstantMass(this);
}

void SGCMQ::form_body_force(const mat& ele_coor, const mat& diff_coor) {
    const IntegrationPlan plan(2, 3, IntegrationPlan::Type::GAUSS);

    body_force.zeros(m_size, m_dof);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        const vec t_vec = plan.coor(I).t();
        const mat jacob = compute_shape_function(t_vec, Order::DER) * ele_coor;
        const mat n_drilling = suanpan::element::form_drilling_shape_function(t_vec, diff_coor);
        const auto t_factor = thickness * plan.weight(I) * det(jacob);
        suanpan::body_force::assemble(body_force, t_factor * compute_shape_function(t_vec, Order::FUN), 2);
        for(auto J = 0u, L = 0u; J < m_node; ++J, L += m_dof) {
            body_force(L + 2, 0) += t_factor * n_drilling(0, L + 2);
            body_force(L + 2, 1) += t_factor * n_drilling(1, L + 2);
        }
    }
}

SGCMQ::SGCMQ(const unsigned T, uvec&& N, const unsigned M, const double TH, const double OL, const char IP)
    : MaterialElement2D(T, m_node, m_dof, std::move(N), uvec{M}, false, {Node::DOF::U1, Node::DOF::U2, Node::DOF::UR3})
    , thickness(TH)
    , objective_length(OL)
    , scheme(IP) {}

int SGCMQ::initialize(const shared_ptr<DomainBase>& D) {
    auto& mat_proto = D->get<Material>(material_tag(0));

    auto& mat_stiff = mat_proto->get_initial_stiffness();

    if(PlaneType::E == mat_proto->get_plane_type()) suanpan::hacker(thickness) = 1.;

    const auto ele_coor = get_coordinate(2);

    access::rw(characteristic_length) = sqrt(suanpan::geometry::shoelace(ele_coor));
    // clang-format off
    const IntegrationPlan plan(2, scheme == 'I' ? 2 : scheme == 'L' ? 4 : 3, scheme == 'I' ? IntegrationPlan::Type::IRONS : scheme == 'L' ? IntegrationPlan::Type::LOBATTO : IntegrationPlan::Type::GAUSS);
    // clang-format on
    const auto diff_coor = form_diff_coor(ele_coor);

    const mat iso_mapping = trans(suanpan::element::quad_isoparametric_mapping() * ele_coor);

    constexpr auto l_size = 12u;

    mat N(l_size, m_size, fill::zeros), H(l_size, l_size, fill::zeros), HT(l_size, l_size, fill::zeros);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        const auto &X = plan(I, 0), &Y = plan(I, 1);

        vec t_vec{X, Y};
        const auto pn = compute_shape_function(t_vec, Order::DER);
        const mat jacob = pn * ele_coor;
        auto& c_pt = int_pt.emplace_back(std::move(t_vec), det(jacob) * plan.weight(I) * thickness, mat_proto->unique_copy());

        const auto poly_stress = suanpan::shape::stress12(iso_mapping * suanpan::element::form_stress_mode(X, Y));
        c_pt.poly_strain = solve(mat_stiff, poly_stress);

        N += c_pt.factor * poly_stress.t() * suanpan::element::form_drilling_b_matrix(solve(jacob, pn), solve(jacob, suanpan::element::form_drilling_shape_derivative(c_pt.coor, diff_coor)));
        H += c_pt.factor * poly_stress.t() * c_pt.poly_strain;
        HT += c_pt.factor * c_pt.poly_strain.t() * mat_stiff * c_pt.poly_strain;
    }

    const mat NT = solve(H, N);

    trial_stiffness = current_stiffness = initial_stiffness = NT.t() * HT * NT;

    for(auto&& I : int_pt) I.poly_strain *= NT;

    form_mass(mat_proto->get_density(), ele_coor, diff_coor);

    form_body_force(ele_coor, diff_coor);

    return SUANPAN_SUCCESS;
}

int SGCMQ::update_status() {
    const auto trial_disp = get_trial_displacement();

    trial_resistance.zeros(m_size);
    trial_stiffness.zeros(m_size, m_size);
    for(const auto& t_pt : int_pt) {
        if(t_pt.m_material->update_trial_status(t_pt.poly_strain * trial_disp) != SUANPAN_SUCCESS) return SUANPAN_FAIL;
        trial_resistance += t_pt.factor * t_pt.poly_strain.t() * t_pt.m_material->get_trial_stress();
        trial_stiffness += t_pt.factor * t_pt.poly_strain.t() * t_pt.m_material->get_trial_stiffness() * t_pt.poly_strain;
    }

    return SUANPAN_SUCCESS;
}

int SGCMQ::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->commit_status();
    return code;
}

int SGCMQ::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->clear_status();
    return code;
}

int SGCMQ::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->reset_status();
    return code;
}

mat SGCMQ::compute_shape_function(const mat& coordinate, const Order order) const { return suanpan::shape::quad(coordinate, order, m_node); }

std::vector<vec> SGCMQ::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt) suanpan::append_to(data, I.m_material->record(P));
    return data;
}

void SGCMQ::print() {
    suanpan_info("A SGCMQ mixed quadrilateral element connects nodes:", node_encoding);
    if(!is_initialized()) return;
    suanpan_info("Material:\n");
    for(size_t I = 0, J = 1; I < int_pt.size(); ++I, ++J) {
        suanpan_info("IP {}:\t", J);
        suanpan_info(int_pt[I].coor);
        int_pt[I].m_material->print();
    }
}

#ifdef SUANPAN_VTK
#include <vtkQuad.h>

vtkSmartPointer<vtkCell> SGCMQ::GetCell() const { return vtkSmartPointer<vtkQuad>::New(); }

mat SGCMQ::GetData(const OutputType P) {
    const auto remap = [&](vec&& in) {
        mat data(6, m_node, fill::zeros);
        data.rows(uvec{0, 1, 5}) = reshape(in, m_dof, m_node);
        return data;
    };

    if(OutputType::A == P) return remap(get_current_acceleration());
    if(OutputType::V == P) return remap(get_current_velocity());
    if(OutputType::U == P) return remap(get_current_displacement());

    if(P == OutputType::S) {
        mat B(3u * static_cast<unsigned>(int_pt.size()), 1);
        mat A(3u * static_cast<unsigned>(int_pt.size()), 12);
        for(unsigned I{0}, J{0}; I < static_cast<unsigned>(int_pt.size()); ++I, J += 3u) {
            B.rows(J, J + 2u) = int_pt[I].m_material->get_current_stress();
            A.rows(J, J + 2u) = suanpan::shape::stress12(int_pt[I].coor);
        }
        mat X;
        if(!solve(X, A, B)) return {};

        mat t_stress(6, m_node, fill::zeros);

        t_stress(uvec{0, 1, 3}, uvec{0}) = suanpan::shape::stress12(-1., -1.) * X;
        t_stress(uvec{0, 1, 3}, uvec{1}) = suanpan::shape::stress12(1., -1.) * X;
        t_stress(uvec{0, 1, 3}, uvec{2}) = suanpan::shape::stress12(1., 1.) * X;
        t_stress(uvec{0, 1, 3}, uvec{3}) = suanpan::shape::stress12(-1., 1.) * X;

        return t_stress;
    }

    mat int_coor(static_cast<uword>(int_pt.size()), 2);
    mat int_data(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        if(auto C = int_pt[I].m_material->record(P); !C.empty()) int_data.col(I) = C[0].resize(6);
        int_coor.row(I) = int_pt[I].coor.t();
    }

    return suanpan::extrapolation::quad(int_coor, int_data, m_node, 2);
}

mat SGCMQ::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement(), m_dof, m_node).eval().head_rows(2); }

#endif
