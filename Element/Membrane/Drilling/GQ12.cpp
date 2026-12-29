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

#include "GQ12.h"

#include <Domain/DomainBase.h>
#include <Element/Utility/MatrixModifier.hpp>
#include <Material/Material2D/Material2D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

GQ12::IntegrationPoint::IntegrationPoint(vec&& C, const double W, unique_ptr<Material>&& M)
    : coor(std::move(C))
    , weight(W)
    , m_material(std::move(M))
    , strain_mat(3, m_size, fill::zeros) {}

mat GQ12::form_drilling_n(const vec& coor, const vec& lxy) {
    mat poly(2, m_size, fill::zeros);

    auto &X = coor(0), &Y = coor(1);

    auto &LX1 = lxy(0), &LX2 = lxy(1), &LX3 = lxy(2), &LX4 = lxy(3);
    auto &LY1 = lxy(4), &LY2 = lxy(5), &LY3 = lxy(6), &LY4 = lxy(7);

    const auto XX = X * X - 1., YY = Y * Y - 1., YP = 1. + Y, YM = 1. - Y, XP = 1. + X, XM = 1. - X;

    poly(0, 2) = LX1 * XX * YM - LX4 * YY * XM;
    poly(0, 5) = LX2 * YY * XP - LX1 * XX * YM;
    poly(0, 8) = LX3 * XX * YP - LX2 * YY * XP;
    poly(0, 11) = LX4 * YY * XM - LX3 * XX * YP;
    poly(1, 2) = LY1 * XX * YM - LY4 * YY * XM;
    poly(1, 5) = LY2 * YY * XP - LY1 * XX * YM;
    poly(1, 8) = LY3 * XX * YP - LY2 * YY * XP;
    poly(1, 11) = LY4 * YY * XM - LY3 * XX * YP;

    return poly /= 16.;
}

GQ12::GQ12(const unsigned T, uvec&& N, const unsigned M, const double TH)
    : MaterialElement2D(T, m_node, m_dof, std::move(N), uvec{M}, false, {Node::DOF::U1, Node::DOF::U2, Node::DOF::UR3})
    , thickness(TH) {}

int GQ12::initialize(const shared_ptr<DomainBase>& D) {
    auto& mat_proto = D->get<Material>(material_tag(0));

    if(PlaneType::E == mat_proto->get_plane_type()) suanpan::hacker(thickness) = 1.;

    auto& mat_stiff = mat_proto->get_initial_stiffness();

    const auto ele_coor = get_coordinate(2);

    access::rw(characteristic_length) = sqrt(suanpan::geometry::shoelace(ele_coor));

    const auto LX1 = ele_coor(1, 1) - ele_coor(0, 1);
    const auto LX2 = ele_coor(2, 1) - ele_coor(1, 1);
    const auto LX3 = ele_coor(3, 1) - ele_coor(2, 1);
    const auto LX4 = ele_coor(0, 1) - ele_coor(3, 1);
    const auto LY1 = ele_coor(0, 0) - ele_coor(1, 0);
    const auto LY2 = ele_coor(1, 0) - ele_coor(2, 0);
    const auto LY3 = ele_coor(2, 0) - ele_coor(3, 0);
    const auto LY4 = ele_coor(3, 0) - ele_coor(0, 0);

    const vec diff_coor{LX1, LX2, LX3, LX4, LY1, LY2, LY3, LY4};

    const IntegrationPlan plan(2, 2, IntegrationPlan::Type::GAUSS);
    const IntegrationPlan mass_plan(2, 3, IntegrationPlan::Type::GAUSS);

    mat pnt(2, 8);

    initial_stiffness.zeros(m_size, m_size);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        vec t_vec{plan(I, 0), plan(I, 1)};
        const auto pn = compute_shape_function(t_vec, 1);
        const mat jacob = pn * ele_coor;
        const mat pn_pxy = solve(jacob, pn);
        auto& c_pt = int_pt.emplace_back(std::move(t_vec), plan(I, 2) * det(jacob) * thickness, mat_proto->unique_copy());

        const auto TX = 2. * plan(I, 0);
        const auto TY = 2. * plan(I, 1);

        const auto AA = plan(I, 0) + 1.;
        const auto BB = plan(I, 0) - 1.;
        const auto CC = plan(I, 1) + 1.;
        const auto DD = plan(I, 1) - 1.;

        pnt(0, 0) = +DD * (LX4 * CC - LX1 * TX);
        pnt(0, 1) = +DD * (LX2 * CC + LX1 * TX);
        pnt(0, 2) = -CC * (LX2 * DD - LX3 * TX);
        pnt(0, 3) = -CC * (LX4 * DD + LX3 * TX);
        pnt(0, 4) = +DD * (LY4 * CC - LY1 * TX);
        pnt(0, 5) = +DD * (LY2 * CC + LY1 * TX);
        pnt(0, 6) = -CC * (LY2 * DD - LY3 * TX);
        pnt(0, 7) = -CC * (LY4 * DD + LY3 * TX);
        pnt(1, 0) = -BB * (LX1 * AA - LX4 * TY);
        pnt(1, 1) = +AA * (LX1 * BB + LX2 * TY);
        pnt(1, 2) = +AA * (LX3 * BB - LX2 * TY);
        pnt(1, 3) = -BB * (LX3 * AA + LX4 * TY);
        pnt(1, 4) = -BB * (LY1 * AA - LY4 * TY);
        pnt(1, 5) = +AA * (LY1 * BB + LY2 * TY);
        pnt(1, 6) = +AA * (LY3 * BB - LY2 * TY);
        pnt(1, 7) = -BB * (LY3 * AA + LY4 * TY);

        const mat pnt_pxy = solve(jacob, 625E-4 * pnt);

        for(unsigned J = 0, K = 0, L = 1, M = 2, N = 4; J < m_node; ++J, K += m_dof, L += m_dof, M += m_dof, ++N) {
            c_pt.strain_mat(0, K) = c_pt.strain_mat(2, L) = pn_pxy(0, J);
            c_pt.strain_mat(2, K) = c_pt.strain_mat(1, L) = pn_pxy(1, J);
            c_pt.strain_mat(0, M) = pnt_pxy(0, J);
            c_pt.strain_mat(1, M) = pnt_pxy(1, N);
            c_pt.strain_mat(2, M) = pnt_pxy(0, N) + pnt_pxy(1, J);
        }

        initial_stiffness += c_pt.strain_mat.t() * mat_stiff * c_pt.strain_mat * c_pt.weight;
    }
    trial_stiffness = current_stiffness = initial_stiffness;

    if(const auto t_density = mat_proto->get_density(); t_density > 0.) {
        initial_mass.zeros(m_size, m_size);
        for(unsigned I{0}; I < mass_plan.n_rows; ++I) {
            const vec t_vec = mass_plan.coor(I).t();
            const auto n = compute_shape_function(t_vec, 0);
            const mat jacob = compute_shape_function(t_vec, 1) * ele_coor;
            mat n_int = form_drilling_n(t_vec, diff_coor);
            for(auto J{0u}, K{0u}; J < m_node; ++J, K += m_dof) n_int(0, K) = n_int(1, K + 1) = n(J);
            initial_mass += t_density * thickness * mass_plan.weight(I) * det(jacob) * n_int.t() * n_int;
        }
        ConstantMass(this);
    }

    body_force.zeros(m_size, m_dof);
    for(unsigned I{0}; I < mass_plan.n_rows; ++I) {
        const vec t_vec = mass_plan.coor(I).t();
        const mat jacob = compute_shape_function(t_vec, 1) * ele_coor;
        const mat n_drilling = form_drilling_n(t_vec, diff_coor);
        const auto t_factor = thickness * mass_plan.weight(I) * det(jacob);
        suanpan::body_force::assemble(body_force, t_factor * compute_shape_function(t_vec, 0), 2);
        for(auto J{0u}, K{0u}; J < m_node; ++J, K += m_dof) {
            body_force(K + 2, 0) += t_factor * n_drilling(0, K + 2);
            body_force(K + 2, 1) += t_factor * n_drilling(1, K + 2);
        }
    }

    return SUANPAN_SUCCESS;
}

int GQ12::update_status() {
    const auto t_disp = get_trial_displacement();

    trial_stiffness.zeros(m_size, m_size);
    trial_resistance.zeros(m_size);
    for(const auto& I : int_pt) {
        if(SUANPAN_SUCCESS != I.m_material->update_trial_status(I.strain_mat * t_disp)) return SUANPAN_FAIL;
        trial_stiffness += I.weight * I.strain_mat.t() * I.m_material->get_trial_stiffness() * I.strain_mat;
        trial_resistance += I.weight * I.strain_mat.t() * I.m_material->get_trial_stress();
    }

    return SUANPAN_SUCCESS;
}

int GQ12::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->commit_status();
    return code;
}

int GQ12::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->clear_status();
    return code;
}

int GQ12::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->reset_status();
    return code;
}

mat GQ12::compute_shape_function(const mat& coordinate, const unsigned order) const {
    switch(order) {
    case 0:
        return suanpan::shape::quad<0>(coordinate, m_node);
    case 1:
        return suanpan::shape::quad<1>(coordinate, m_node);
    default:
        throw std::invalid_argument("order needs to be either 0 or 1");
    }
}

std::vector<vec> GQ12::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt) suanpan::append_to(data, I.m_material->record(P));
    return data;
}

void GQ12::print() {
    suanpan_info("A GQ12 element.\n");
    if(!is_initialized()) return;
    suanpan_info("Material:\n");
    for(size_t I = 0; I < int_pt.size(); ++I) {
        suanpan_info("IP {}:\t", I + 1);
        int_pt[I].m_material->print();
    }
}

#ifdef SUANPAN_VTK
#include <vtkQuad.h>

vtkSmartPointer<vtkCell> GQ12::GetCell() const { return vtkSmartPointer<vtkQuad>::New(); }

mat GQ12::GetData(const OutputType P) {
    const auto remap = [&](vec&& in) {
        mat data(6, m_node, fill::zeros);
        data.rows(uvec{0, 1, 5}) = reshape(in, m_dof, m_node);
        return data;
    };

    if(OutputType::A == P) return remap(get_current_acceleration());
    if(OutputType::V == P) return remap(get_current_velocity());
    if(OutputType::U == P) return remap(get_current_displacement());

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

mat GQ12::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement(), m_dof, m_node).eval().head_rows(2); }

#endif
