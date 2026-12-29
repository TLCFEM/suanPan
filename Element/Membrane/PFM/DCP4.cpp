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

#include "DCP4.h"

#include <Domain/DomainBase.h>
#include <Material/Material2D/Material2D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

const uvec DCP4::u_dof{0, 1, 3, 4, 6, 7, 9, 10};
const uvec DCP4::d_dof{2, 5, 8, 11};

DCP4::IntegrationPoint::IntegrationPoint(vec&& C, const double W, unique_ptr<Material>&& M, mat&& N, mat&& PNPXY)
    : coor(std::move(C))
    , weight(W)
    , m_material(std::move(M))
    , n_mat(std::move(N))
    , pn_mat(std::move(PNPXY))
    , b_mat(3, 8, fill::zeros) {}

int DCP4::IntegrationPoint::commit_status() {
    current_h = trial_h;
    return m_material->commit_status();
}

int DCP4::IntegrationPoint::clear_status() {
    current_h = trial_h = 0.;
    return m_material->clear_status();
}

int DCP4::IntegrationPoint::reset_status() {
    trial_h = current_h;
    return m_material->reset_status();
}

DCP4::DCP4(const unsigned T, uvec&& N, const unsigned M, const double CL, const double RR, const double TH, const bool MN)
    : MaterialElement2D(T, m_node, m_dof, std::move(N), uvec{M}, false, {Node::DOF::U1, Node::DOF::U2, Node::DOF::DAMAGE})
    , monolithic(MN)
    , release_rate(RR)
    , thickness(TH) { access::rw(characteristic_length) = CL; }

int DCP4::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    if(PlaneType::E == material_proto->get_plane_type()) suanpan::hacker(thickness) = 1.;

    const auto ele_coor = get_coordinate(2);

    if(characteristic_length < 0.) access::rw(characteristic_length) = 2. * std::sqrt(suanpan::geometry::shoelace(ele_coor));

    auto& ini_stiffness = material_proto->get_initial_stiffness();

    const IntegrationPlan plan(2, 2, IntegrationPlan::Type::GAUSS);

    initial_stiffness.zeros(m_size, m_size);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        vec t_vec{plan(I, 0), plan(I, 1)};
        mat n_mat = suanpan::shape::quad(t_vec, 0);
        const auto pn = suanpan::shape::quad(t_vec, 1);
        const mat jacob = pn * ele_coor;
        auto& c_pt = int_pt.emplace_back(std::move(t_vec), plan(I, 2) * det(jacob), material_proto->unique_copy(), std::move(n_mat), solve(jacob, pn));

        for(unsigned J{0}, K{0}, L{1}; J < m_node; ++J, K += 2, L += 2) {
            c_pt.b_mat(0, K) = c_pt.b_mat(2, L) = c_pt.pn_mat(0, J);
            c_pt.b_mat(2, K) = c_pt.b_mat(1, L) = c_pt.pn_mat(1, J);
        }
        initial_stiffness(u_dof, u_dof) += c_pt.weight * thickness * c_pt.b_mat.t() * ini_stiffness * c_pt.b_mat;
        initial_stiffness(d_dof, d_dof) += c_pt.weight * thickness * release_rate / characteristic_length * c_pt.n_mat.t() * c_pt.n_mat;
        initial_stiffness(d_dof, d_dof) += c_pt.weight * thickness * release_rate * characteristic_length * c_pt.pn_mat.t() * c_pt.pn_mat;
    }
    trial_stiffness = current_stiffness = initial_stiffness;

    if(const auto density = material_proto->get_density(); density > 0.) {
        const auto mass_per_area = density * thickness;
        initial_mass.zeros(m_size, m_size);
        for(const auto& I : int_pt) {
            const auto factor = mass_per_area * I.weight;
            for(unsigned J{0}; J < m_node; ++J)
                for(unsigned K{0}; K < m_node; ++K) {
                    const auto mass = factor * I.n_mat(J) * I.n_mat(K);
                    initial_mass(J * m_dof, K * m_dof) += mass;
                    initial_mass(J * m_dof + 1u, K * m_dof + 1u) += mass;
                }
        }
        ConstantMass(this);
    }

    body_force.zeros(m_size, m_dof);
    for(const auto& I : int_pt) {
        const auto weight = thickness * I.weight;
        for(unsigned J{0}; J < m_node; ++J)
            for(unsigned K{0}; K < 2; ++K) body_force(J * m_dof + K, K) += weight * I.n_mat(J);
    }

    return SUANPAN_SUCCESS;
}

int DCP4::update_status() {
    const auto t_disp = get_trial_displacement();

    const vec t_damage = t_disp(d_dof);

    trial_stiffness.zeros(m_size, m_size);
    trial_resistance.zeros(m_size);

    for(auto& I : int_pt) {
        vec t_strain(3, fill::zeros);
        for(unsigned J{0}, K{0}, L{1}; J < m_node; ++J, K += m_dof, L += m_dof) {
            t_strain(0) += t_disp(K) * I.pn_mat(0, J);
            t_strain(1) += t_disp(L) * I.pn_mat(1, J);
            t_strain(2) += t_disp(K) * I.pn_mat(1, J) + t_disp(L) * I.pn_mat(0, J);
        }

        if(I.m_material->update_trial_status(t_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

        const auto pow_term = 1. - dot(t_damage, I.n_mat);
        const auto damage = std::min(1., std::pow(pow_term, 2.) + std::numeric_limits<float>::epsilon());
        const auto t_factor = I.weight * thickness;

        I.trial_h = .5 * dot(I.m_material->get_trial_strain(), I.m_material->get_trial_stress());

        auto actual_h = I.current_h;
        if(I.trial_h < I.current_h) I.trial_h = I.current_h;
        else if(monolithic) {
            const mat couple_mat = t_factor * 2. * pow_term * I.b_mat.t() * I.m_material->get_trial_stress() * I.n_mat;
            trial_stiffness(u_dof, d_dof) -= couple_mat;
            trial_stiffness(d_dof, u_dof) -= couple_mat.t();
            actual_h = I.trial_h;
        }

        trial_stiffness(u_dof, u_dof) += t_factor * damage * I.b_mat.t() * I.m_material->get_trial_stiffness() * I.b_mat;
        trial_stiffness(d_dof, d_dof) += t_factor * (2. * actual_h + release_rate / characteristic_length) * I.n_mat.t() * I.n_mat + t_factor * release_rate * characteristic_length * I.pn_mat.t() * I.pn_mat;

        trial_resistance(u_dof) += t_factor * damage * I.b_mat.t() * I.m_material->get_trial_stress();
        trial_resistance(d_dof) -= t_factor * 2. * actual_h * I.n_mat.t();
    }

    trial_resistance(d_dof) += trial_stiffness(d_dof, d_dof) * t_damage;

    return SUANPAN_SUCCESS;
}

int DCP4::commit_status() {
    auto code = 0;
    for(auto& I : int_pt) code += I.commit_status();
    return code;
}

int DCP4::clear_status() {
    auto code = 0;
    for(auto& I : int_pt) code += I.clear_status();
    return code;
}

int DCP4::reset_status() {
    auto code = 0;
    for(auto& I : int_pt) code += I.reset_status();
    return code;
}

std::vector<vec> DCP4::record(const OutputType P) const {
    if(OutputType::DAMAGE == P) return {get_current_displacement()(d_dof)};

    std::vector<vec> data;
    for(const auto& I : int_pt) suanpan::append_to(data, I.m_material->record(P));
    return data;
}

void DCP4::print() {
    suanpan_info("A four-node membrane element (DCP4){}.\n", nlgeom ? " with nonlinear geometry (TL formulation)" : "");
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

vtkSmartPointer<vtkCell> DCP4::GetCell() const { return vtkSmartPointer<vtkQuad>::New(); }

mat DCP4::GetData(const OutputType P) {
    if(OutputType::A == P) return resize(reshape(get_current_acceleration()(u_dof), 2, m_node), 6, m_node);
    if(OutputType::V == P) return resize(reshape(get_current_velocity()(u_dof), 2, m_node), 6, m_node);
    if(OutputType::U == P) return resize(reshape(get_current_displacement()(u_dof), 2, m_node), 6, m_node);

    if(OutputType::DAMAGE == P) return get_current_displacement()(d_dof).t();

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

mat DCP4::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement()(u_dof), 2, m_node); }

#endif
