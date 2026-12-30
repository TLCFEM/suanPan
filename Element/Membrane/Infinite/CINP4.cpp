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

#include "CINP4.h"

#include <Domain/DomainBase.h>
#include <Element/ElementUtility.h>
#include <Material/Material2D/Material2D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

CINP4::IntegrationPoint::IntegrationPoint(vec&& C, const double W, unique_ptr<Material>&& M, mat&& PNPXY)
    : coor(std::move(C))
    , weight(W)
    , m_material(std::move(M))
    , pn_pxy(std::move(PNPXY))
    , strain_mat(3, m_size, fill::zeros) {}

mat CINP4::compute_mapping(const vec& XY) {
    mat pm_pxy(2, 4);

    /*
     * M1=(1-S)*T/(T-1);
     * M2=(1+S)*T/(T-1);
     * M3=.5*(1+S)*(1+T)/(1-T);
     * M4=.5*(1-S)*(1+T)/(1-T);
     */

    const auto& X = XY(0);
    const auto& Y = XY(1);

    const auto YM = Y - 1.;
    const auto Y2 = YM * YM;

    pm_pxy(0) = -(pm_pxy(2) = Y / YM);
    pm_pxy(7) = -(pm_pxy(1) = (X - 1.) / Y2);
    pm_pxy(3) = -(pm_pxy(5) = (X + 1.) / Y2);
    pm_pxy(4) = -(pm_pxy(6) = .5 * (Y + 1.) / YM);

    return pm_pxy;
}

mat CINP4::compute_n(const vec& XY) {
    const auto& S = XY(0);
    const auto& T = XY(1);

    mat n(4, 1);

    const auto PS = 1. + S;
    const auto MS = 1. - S;
    const auto TT = T * T;

    n(0) = .25 * MS * (TT - T);
    n(1) = .25 * PS * (TT - T);
    n(2) = .5 * PS * (1. - TT);
    n(3) = .5 * MS * (1. - TT);

    return n;
}

mat CINP4::compute_dn(const vec& XY) {
    const auto& S = XY(0);
    const auto& T = XY(1);

    mat pn(2, 4);

    const auto TT = T * T;
    const auto TM = T - 1.;
    const auto SP = S + 1.;
    const auto SM = S - 1.;

    pn(0) = -(pn(2) = .25 * T * TM);
    pn(4) = -(pn(6) = .5 * TT - .5);

    pn(1) = -.25 * (TM + T) * SM;
    pn(3) = .25 * (TM + T) * SP;
    pn(5) = -T * SP;
    pn(7) = T * SM;

    return pn;
}

CINP4::CINP4(const unsigned T, uvec&& N, const unsigned M, const double TH)
    : MaterialElement2D(T, m_node, m_dof, std::move(N), uvec{M}, false, {Node::DOF::U1, Node::DOF::U2})
    , thickness(TH) {}

int CINP4::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    if(PlaneType::E == material_proto->get_plane_type()) suanpan::hacker(thickness) = 1.;

    const auto ele_coor = get_coordinate(2);

    auto& ini_stiffness = material_proto->get_initial_stiffness();

    const IntegrationPlan plan(2, 2, IntegrationPlan::Type::GAUSS);

    initial_stiffness.zeros(m_size, m_size);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        vec t_vec = plan.coor(I).t();
        const mat jacob = compute_mapping(t_vec) * ele_coor;
        auto& c_pt = int_pt.emplace_back(std::move(t_vec), plan.weight(I) * det(jacob) * thickness, material_proto->unique_copy(), solve(jacob, compute_dn(t_vec)));

        for(unsigned J{0}, K{0}, L{1}; J < m_node; ++J, K += m_dof, L += m_dof) {
            c_pt.strain_mat(0, K) = c_pt.strain_mat(2, L) = c_pt.pn_pxy(0, J);
            c_pt.strain_mat(2, K) = c_pt.strain_mat(1, L) = c_pt.pn_pxy(1, J);
        }
        initial_stiffness += c_pt.weight * c_pt.strain_mat.t() * ini_stiffness * c_pt.strain_mat;
    }
    trial_stiffness = current_stiffness = initial_stiffness;

    return SUANPAN_SUCCESS;
}

int CINP4::update_status() {
    const auto t_disp = get_trial_displacement();

    trial_stiffness.zeros(m_size, m_size);
    trial_resistance.zeros(m_size);

    for(const auto& I : int_pt) {
        vec t_strain(3, fill::zeros);
        for(unsigned J{0}, K{0}, L{1}; J < m_node; ++J, K += m_dof, L += m_dof) {
            t_strain(0) += t_disp(K) * I.pn_pxy(0, J);
            t_strain(1) += t_disp(L) * I.pn_pxy(1, J);
            t_strain(2) += t_disp(K) * I.pn_pxy(1, J) + t_disp(L) * I.pn_pxy(0, J);
        }

        if(I.m_material->update_trial_status(t_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

        suanpan::element::accumulate_quad_stiffness(trial_stiffness, I.m_material->get_trial_stiffness(), I.strain_mat, I.weight);
        trial_resistance += I.weight * I.strain_mat.t() * I.m_material->get_trial_stress();
    }

    return SUANPAN_SUCCESS;
}

int CINP4::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->commit_status();
    return code;
}

int CINP4::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->clear_status();
    return code;
}

int CINP4::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->reset_status();
    return code;
}

std::vector<vec> CINP4::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt) suanpan::append_to(data, I.m_material->record(P));
    return data;
}

void CINP4::print() {
    suanpan_info("CINP4 element (doi:10.1016/0045-7949(84)90019-1) connects: ", node_encoding);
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

vtkSmartPointer<vtkCell> CINP4::GetCell() const { return vtkSmartPointer<vtkQuad>::New(); }

mat CINP4::GetData(const OutputType P) {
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

mat CINP4::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement(), m_dof, m_node); }

#endif
