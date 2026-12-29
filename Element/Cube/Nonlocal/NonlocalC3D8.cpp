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

#include "NonlocalC3D8.h"

#include <Domain/DomainBase.h>
#include <Material/Material3D/Material3D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

const uvec NonlocalC3D8::UD{0, 1, 2, 4, 5, 6, 8, 9, 10, 12, 13, 14, 16, 17, 18, 20, 21, 22, 24, 25, 26, 28, 29, 30};
const uvec NonlocalC3D8::DD{3, 7, 11, 15, 19, 23, 27, 31};

NonlocalC3D8::IntegrationPoint::IntegrationPoint(vec&& C, const double W, const shared_ptr<Material>& M, const mat& N, const mat& P)
    : coor(std::move(C))
    , weight(W)
    , c_material(M->unique_copy())
    , strain_mat(7, c_size) {
    for(auto I = 0u, J = 0u, K = 1u, L = 2u, Q = 3u; I < c_node; ++I, J += c_dof, K += c_dof, L += c_dof, Q += c_dof) {
        strain_mat(0, J) = strain_mat(3, K) = strain_mat(5, L) = P(0, I);
        strain_mat(3, J) = strain_mat(1, K) = strain_mat(4, L) = P(1, I);
        strain_mat(5, J) = strain_mat(4, K) = strain_mat(2, L) = P(2, I);
        strain_mat(6, Q) = N(I);
    }
}

NonlocalC3D8::NonlocalC3D8(const unsigned T, uvec&& N, const unsigned M)
    : MaterialElement3D(T, c_node, c_dof, std::move(N), uvec{M}, false, {Node::DOF::U1, Node::DOF::U2, Node::DOF::U3, Node::DOF::NL1}) {}

int NonlocalC3D8::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    if(material_proto->nonlocal_size() != 1u) {
        suanpan_error("Element {} requires a nonlocal material with size 1, but got {}.\n", get_tag(), material_proto->nonlocal_size());
        return SUANPAN_FAIL;
    }

    auto& ini_stiffness = material_proto->get_initial_stiffness();
    const auto ele_coor = get_coordinate(3);

    const IntegrationPlan plan(3, 2, IntegrationPlan::Type::GAUSS);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);

    const_mat.zeros(DD.n_elem, DD.n_elem);
    initial_stiffness.zeros(c_size, c_size);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        vec t_vec{plan(I, 0), plan(I, 1), plan(I, 2)};
        const auto pn = suanpan::shape::cube(t_vec, 1);
        const mat jacob = pn * ele_coor;
        const auto n_mat = suanpan::shape::cube(t_vec, 0);
        const mat pn_mat = solve(jacob, pn);

        auto& c_pt = int_pt.emplace_back(std::move(t_vec), plan(I, 3) * det(jacob), material_proto, n_mat, pn_mat);

        const_mat -= c_pt.weight * pn_mat.t() * pn_mat;
        initial_stiffness += c_pt.weight * c_pt.strain_mat.t() * ini_stiffness * c_pt.strain_mat;
    }

    initial_stiffness(DD, DD) += const_mat;
    trial_stiffness = current_stiffness = initial_stiffness;

    if(const auto density = material_proto->get_density(); density > 0.) {
        initial_mass.zeros(c_size, c_size);
        for(const auto& I : int_pt) {
            const auto n = suanpan::shape::cube(I.coor, 0, c_node);
            const auto factor = density * I.weight;
            for(unsigned J{0}; J < c_node; ++J)
                for(unsigned K{0}; K < c_node; ++K) {
                    const auto mass = factor * n(J) * n(K);
                    for(unsigned L{0}; L < 3; ++L) initial_mass(J * c_dof + L, K * c_dof + L) += mass;
                }
        }
        ConstantMass(this);
    }

    body_force.zeros(c_size, c_dof);
    for(const auto& I : int_pt) {
        const auto n = suanpan::shape::cube(I.coor, 0, c_node);
        for(unsigned J{0}; J < c_node; ++J)
            for(unsigned K{0}; K < 3; ++K) body_force(J * c_dof + K, K) += I.weight * n(J);
    }

    return SUANPAN_SUCCESS;
}

int NonlocalC3D8::update_status() {
    const auto t_disp = get_trial_displacement();

    trial_stiffness.zeros(c_size, c_size);
    trial_resistance.zeros(c_size);

    for(const auto& I : int_pt) {
        if(I.c_material->update_trial_status(I.strain_mat * t_disp) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

        trial_resistance += I.weight * I.strain_mat.t() * I.c_material->get_trial_stress();
        trial_stiffness += I.weight * I.strain_mat.t() * I.c_material->get_trial_stiffness() * I.strain_mat;
    }

    trial_stiffness(DD, DD) += const_mat;
    trial_resistance(DD) += const_mat * t_disp(DD);

    return SUANPAN_SUCCESS;
}

int NonlocalC3D8::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.c_material->commit_status();
    return code;
}

int NonlocalC3D8::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.c_material->clear_status();
    return code;
}

int NonlocalC3D8::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.c_material->reset_status();
    return code;
}

std::vector<vec> NonlocalC3D8::record(const OutputType P) const {
    if(OutputType::NONLOCAL == P) return {get_current_displacement()(DD)};

    std::vector<vec> data;
    for(const auto& I : int_pt) suanpan::append_to(data, I.c_material->record(P));
    return data;
}

void NonlocalC3D8::print() {
    suanpan_info("NonlocalC3D8 element connects:", node_encoding);
    if(!is_initialized()) return;
    suanpan_info("Material:\n");
    for(const auto& t_pt : int_pt) {
        t_pt.c_material->print();
        suanpan_info("Strain:", t_pt.c_material->get_current_strain());
        suanpan_info("Stress:", t_pt.c_material->get_current_stress());
    }
}

#ifdef SUANPAN_VTK
#include <vtkHexahedron.h>

vtkSmartPointer<vtkCell> NonlocalC3D8::GetCell() const { return vtkSmartPointer<vtkHexahedron>::New(); }

mat NonlocalC3D8::GetData(const OutputType P) {
    if(OutputType::A == P) return resize(reshape(get_current_acceleration()(UD), 3, c_node), 6, c_node);
    if(OutputType::V == P) return resize(reshape(get_current_velocity()(UD), 3, c_node), 6, c_node);
    if(OutputType::U == P) return resize(reshape(get_current_displacement()(UD), 3, c_node), 6, c_node);

    if(OutputType::NONLOCAL == P) return get_current_displacement()(DD).t();

    mat int_coor(static_cast<uword>(int_pt.size()), 3);
    mat int_data(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        if(auto C = int_pt[I].c_material->record(P); !C.empty()) int_data.col(I) = C[0].resize(6);
        int_coor.row(I) = int_pt[I].coor.t();
    }

    return suanpan::extrapolation::hex<8>(int_coor, int_data);
}

mat NonlocalC3D8::GetDeformation(const double amplifier) { return get_coordinate(3).t() + amplifier * reshape(get_current_displacement()(UD), 3, c_node); }

#endif
