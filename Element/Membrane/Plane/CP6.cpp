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

#include "CP6.h"

#include <Domain/DomainBase.h>
#include <Material/Material2D/Material2D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>
#include <Toolbox/tensor.h>

CP6::IntegrationPoint::IntegrationPoint(vec&& C, const double W, unique_ptr<Material>&& M, mat&& P)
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

CP6::CP6(const unsigned T, uvec&& NT, const unsigned MT, const double TH, const bool R)
    : MaterialElement2D(T, m_node, m_dof, std::move(NT), uvec{MT}, R, {Node::DOF::U1, Node::DOF::U2})
    , thickness(TH) {}

int CP6::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    if(PlaneType::E == material_proto->get_plane_type()) suanpan::hacker(thickness) = 1.;

    mat ele_coor(m_node, m_node, fill::none);
    ele_coor.col(0).fill(1.);
    ele_coor.cols(1, 2) = get_coordinate(2);
    ele_coor.col(3) = ele_coor.col(1) % ele_coor.col(2);
    ele_coor.col(4) = square(ele_coor.col(1));
    ele_coor.col(5) = square(ele_coor.col(2));

    const mat inv_coor = inv(ele_coor);

    area = .5 * std::fabs(det(ele_coor(span(0, 2), span(0, 2))));

    access::rw(characteristic_length) = std::sqrt(area);

    auto& ini_stiffness = material_proto->get_initial_stiffness();

    initial_stiffness.zeros(m_size, m_size);

    int_pt.clear();
    int_pt.reserve(3);
    for(auto I = 0; I < 3; ++I) {
        vec coor{ele_coor(I + 3u, 1), ele_coor(I + 3u, 2)};
        mat pnp_xy = suanpan::shape::triangle(coor, 1) * inv_coor;
        const auto& c_pt = int_pt.emplace_back(std::move(coor), area * thickness / 3., material_proto->unique_copy(), std::move(pnp_xy));

        initial_stiffness += c_pt.weight * c_pt.strain_mat.t() * ini_stiffness * c_pt.strain_mat;
    }
    trial_stiffness = current_stiffness = initial_stiffness;

    if(const auto density = material_proto->get_density(); density > 0.) {
        const IntegrationPlan mass_plan(2, 4, IntegrationPlan::Type::TRIANGLE);

        initial_mass.zeros(m_size, m_size);
        for(auto I{0u}; I < mass_plan.n_rows; ++I) {
            const vec coor = trans(mass_plan.coor(I) * ele_coor.head_rows(3).cols(1, 2));
            const rowvec n_int = suanpan::shape::triangle(coor, 0) * inv_coor;
            const auto factor = density * area * thickness * mass_plan.weight(I);
            for(auto J{0u}, L{0u}; J < m_node; ++J, L += m_dof)
                for(auto K{0u}, M{0u}; K < m_node; ++K, M += m_dof) {
                    const auto contribution = factor * n_int(J) * n_int(K);
                    for(uword N{0}; N < static_cast<uword>(m_dof); ++N) initial_mass(L + N, M + N) += contribution;
                }
        }
        ConstantMass(this);
    }

    body_force.zeros(m_size, m_dof);
    for(const auto& I : int_pt) {
        const rowvec n_int = I.weight * suanpan::shape::triangle(I.coor, 0) * inv_coor;
        for(auto J = 0u, L = 0u; J < m_node; ++J, L += m_dof)
            for(uword K{0}; K < m_dof; ++K) body_force(L + K, K) += n_int(J);
    }

    return SUANPAN_SUCCESS;
}

int CP6::update_status() {
    trial_stiffness.zeros(m_size, m_size);
    trial_resistance.zeros(m_size);

    if(nlgeom) {
        trial_geometry.zeros(m_size, m_size);

        const mat ele_disp = reshape(get_trial_displacement(), m_dof, m_node);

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

            auto& t_stress = I.m_material->get_trial_stress();

            const auto sigma = suanpan::tensor::stress::to_tensor(t_stress);

            for(unsigned J{0}, L{0}, M{1}; J < m_node; ++J, L += m_dof, M += m_dof) {
                const vec t_vec = sigma * I.pn_pxy.col(J);
                auto t_factor = I.weight * dot(I.pn_pxy.col(J), t_vec);
                trial_geometry(L, L) += t_factor;
                trial_geometry(M, M) += t_factor;
                for(auto K = J + 1, N = m_dof * K, O = N + 1; K < m_node; ++K, N += m_dof, O += m_dof) {
                    t_factor = I.weight * dot(I.pn_pxy.col(K), t_vec);
                    trial_geometry(N, L) += t_factor;
                    trial_geometry(O, M) += t_factor;
                    trial_geometry(L, N) += t_factor;
                    trial_geometry(M, O) += t_factor;
                }
            }

            trial_stiffness += I.weight * BN.t() * I.m_material->get_trial_stiffness() * BN;
            trial_resistance += I.weight * BN.t() * t_stress;
        }
    }
    else
        for(const auto& I : int_pt) {
            vec t_strain(3, fill::zeros);
            for(unsigned J{0}; J < m_node; ++J) {
                const auto& t_disp = node_ptr[J].lock()->get_trial_displacement();
                t_strain(0) += t_disp(0) * I.pn_pxy(0, J);
                t_strain(1) += t_disp(1) * I.pn_pxy(1, J);
                t_strain(2) += t_disp(0) * I.pn_pxy(1, J) + t_disp(1) * I.pn_pxy(0, J);
            }
            if(I.m_material->update_trial_status(t_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

            trial_stiffness += I.weight * I.strain_mat.t() * I.m_material->get_trial_stiffness() * I.strain_mat;
            trial_resistance += I.weight * I.strain_mat.t() * I.m_material->get_trial_stress();
        }

    return SUANPAN_SUCCESS;
}

int CP6::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->commit_status();
    return code;
}

int CP6::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->clear_status();
    return code;
}

int CP6::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->reset_status();
    return code;
}

std::vector<vec> CP6::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt) suanpan::append_to(data, I.m_material->record(P));
    return data;
}

void CP6::print() {
    suanpan_info("CP6 element connects:", node_encoding);
    if(!is_initialized()) return;
    suanpan_info("Material:\n");
    for(const auto& I : int_pt) I.m_material->print();
}

#ifdef SUANPAN_VTK
#include <vtkQuadraticTriangle.h>

vtkSmartPointer<vtkCell> CP6::GetCell() const { return vtkSmartPointer<vtkQuadraticTriangle>::New(); }

mat CP6::GetData(const OutputType P) {
    if(OutputType::A == P) return reshape(get_current_acceleration(), m_dof, m_node);
    if(OutputType::V == P) return reshape(get_current_velocity(), m_dof, m_node);
    if(OutputType::U == P) return reshape(get_current_displacement(), m_dof, m_node);

    mat int_coor(static_cast<uword>(int_pt.size()), 2);
    mat int_data(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        if(auto C = int_pt[I].m_material->record(P); !C.empty()) int_data.col(I) = C[0].resize(6);
        int_coor.row(I) = int_pt[I].coor.t();
    }

    return suanpan::extrapolation::triangle(int_coor, int_data, get_coordinate(2));
}

mat CP6::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement(), m_dof, m_node); }

#endif
