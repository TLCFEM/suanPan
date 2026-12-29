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

#include "DC3D8.h"

#include <Domain/DomainBase.h>
#include <Material/Material3D/Material3D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

const uvec DC3D8::u_dof{0, 1, 2, 4, 5, 6, 8, 9, 10, 12, 13, 14, 16, 17, 18, 20, 21, 22, 24, 25, 26, 28, 29, 30};
const uvec DC3D8::d_dof{3, 7, 11, 15, 19, 23, 27, 31};

DC3D8::IntegrationPoint::IntegrationPoint(vec&& C, const double W, unique_ptr<Material>&& M, mat&& N, mat&& P)
    : coor(std::move(C))
    , weight(W)
    , c_material(std::move(M))
    , n_mat(std::move(N))
    , pn_mat(std::move(P))
    , strain_mat(6, 24) {
    for(auto I = 0u, J = 0u, K = 1u, L = 2u; I < c_node; ++I, J += 3, K += 3, L += 3) {
        strain_mat(0, J) = strain_mat(3, K) = strain_mat(5, L) = pn_mat(0, I);
        strain_mat(3, J) = strain_mat(1, K) = strain_mat(4, L) = pn_mat(1, I);
        strain_mat(5, J) = strain_mat(4, K) = strain_mat(2, L) = pn_mat(2, I);
    }
}

int DC3D8::IntegrationPoint::commit_status() {
    current_h = trial_h;
    return c_material->commit_status();
}

int DC3D8::IntegrationPoint::clear_status() {
    current_h = trial_h = 0.;
    return c_material->clear_status();
}

int DC3D8::IntegrationPoint::reset_status() {
    trial_h = current_h;
    return c_material->reset_status();
}

DC3D8::DC3D8(const unsigned T, uvec&& N, const unsigned M, const double CL, const double RR, const bool MN)
    : MaterialElement3D(T, c_node, c_dof, std::move(N), uvec{M}, false, {Node::DOF::U1, Node::DOF::U2, Node::DOF::U3, Node::DOF::DAMAGE})
    , monolithic(MN)
    , release_rate(RR) { access::rw(characteristic_length) = CL; }

int DC3D8::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    const IntegrationPlan plan(3, 2, IntegrationPlan::Type::GAUSS);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);

    const auto ele_coor = get_coordinate(3);
    auto volume{0.};
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        vec t_vec{plan(I, 0), plan(I, 1), plan(I, 2)};
        const auto pn = suanpan::shape::cube(t_vec, 1);
        const mat jacob = pn * ele_coor;
        volume += int_pt.emplace_back(std::move(t_vec), plan(I, 3) * det(jacob), material_proto->unique_copy(), suanpan::shape::cube(t_vec, 0), solve(jacob, pn)).weight;
    }
    if(characteristic_length < 0.) access::rw(characteristic_length) = std::cbrt(volume);

    auto& ini_stiffness = material_proto->get_initial_stiffness();
    initial_stiffness.zeros(c_size, c_size);
    for(const auto& I : int_pt) {
        initial_stiffness(u_dof, u_dof) += I.weight * I.strain_mat.t() * ini_stiffness * I.strain_mat;
        initial_stiffness(d_dof, d_dof) += I.weight * release_rate / characteristic_length * I.n_mat.t() * I.n_mat;
        initial_stiffness(d_dof, d_dof) += I.weight * release_rate * characteristic_length * I.pn_mat.t() * I.pn_mat;
    }
    trial_stiffness = current_stiffness = initial_stiffness;

    if(const auto density = material_proto->get_density(); density > 0.) {
        initial_mass.zeros(c_size, c_size);
        for(const auto& I : int_pt) {
            const auto factor = density * I.weight;
            for(unsigned J{0}; J < c_node; ++J)
                for(unsigned K{0}; K < c_node; ++K) {
                    const auto mass = factor * I.n_mat(J) * I.n_mat(K);
                    for(unsigned L{0}; L < 3; ++L) initial_mass(J * c_dof + L, K * c_dof + L) += mass;
                }
        }
        ConstantMass(this);
    }

    body_force.zeros(c_size, c_dof);
    for(const auto& I : int_pt)
        for(unsigned J{0}; J < c_node; ++J)
            for(unsigned K{0}; K < 3; ++K) body_force(J * c_dof + K, K) += I.weight * I.n_mat(J);

    return SUANPAN_SUCCESS;
}

int DC3D8::update_status() {
    const auto t_disp = get_trial_displacement();

    const vec t_damage = t_disp(d_dof);

    trial_stiffness.zeros(c_size, c_size);
    trial_resistance.zeros(c_size);

    for(auto& I : int_pt) {
        if(I.c_material->update_trial_status(I.strain_mat * t_disp(u_dof)) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

        const auto pow_term = 1. - dot(t_damage, I.n_mat);
        const auto damage = std::min(1., std::pow(pow_term, 2.) + std::numeric_limits<float>::epsilon());

        I.trial_h = .5 * dot(I.c_material->get_trial_strain(), I.c_material->get_trial_stress());

        auto actual_h = I.current_h;
        if(I.trial_h < I.current_h) I.trial_h = I.current_h;
        else if(monolithic) {
            const mat couple_mat = I.weight * 2. * pow_term * I.strain_mat.t() * I.c_material->get_trial_stress() * I.n_mat;
            trial_stiffness(u_dof, d_dof) -= couple_mat;
            trial_stiffness(d_dof, u_dof) -= couple_mat.t();
            actual_h = I.trial_h;
        }

        trial_stiffness(u_dof, u_dof) += I.weight * damage * I.strain_mat.t() * I.c_material->get_trial_stiffness() * I.strain_mat;
        trial_stiffness(d_dof, d_dof) += I.weight * (2. * actual_h + release_rate / characteristic_length) * I.n_mat.t() * I.n_mat + I.weight * release_rate * characteristic_length * I.pn_mat.t() * I.pn_mat;

        trial_resistance(u_dof) += I.weight * damage * I.strain_mat.t() * I.c_material->get_trial_stress();
        trial_resistance(d_dof) -= I.weight * 2. * actual_h * I.n_mat.t();
    }

    trial_resistance(d_dof) += trial_stiffness(d_dof, d_dof) * t_damage;

    return SUANPAN_SUCCESS;
}

int DC3D8::commit_status() {
    auto code = 0;
    for(auto& I : int_pt) code += I.commit_status();
    return code;
}

int DC3D8::clear_status() {
    auto code = 0;
    for(auto& I : int_pt) code += I.clear_status();
    return code;
}

int DC3D8::reset_status() {
    auto code = 0;
    for(auto& I : int_pt) code += I.reset_status();
    return code;
}

std::vector<vec> DC3D8::record(const OutputType P) const {
    if(OutputType::DAMAGE == P) return {get_current_displacement()(d_dof)};

    std::vector<vec> data;
    for(const auto& I : int_pt) suanpan::append_to(data, I.c_material->record(P));
    return data;
}

void DC3D8::print() {
    suanpan_info("DC3D8 element connects:", node_encoding);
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

vtkSmartPointer<vtkCell> DC3D8::GetCell() const { return vtkSmartPointer<vtkHexahedron>::New(); }

mat DC3D8::GetData(const OutputType P) {
    if(OutputType::A == P) return resize(reshape(get_current_acceleration()(u_dof), 3, c_node), 6, c_node);
    if(OutputType::V == P) return resize(reshape(get_current_velocity()(u_dof), 3, c_node), 6, c_node);
    if(OutputType::U == P) return resize(reshape(get_current_displacement()(u_dof), 3, c_node), 6, c_node);

    if(OutputType::DAMAGE == P) return get_current_displacement()(d_dof).t();

    mat int_coor(static_cast<uword>(int_pt.size()), 3);
    mat int_data(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        if(auto C = int_pt[I].c_material->record(P); !C.empty()) int_data.col(I) = C[0].resize(6);
        int_coor.row(I) = int_pt[I].coor.t();
    }

    return suanpan::extrapolation::hex<8>(int_coor, int_data);
}

mat DC3D8::GetDeformation(const double amplifier) { return get_coordinate(3).t() + amplifier * reshape(get_current_displacement()(u_dof), 3, c_node); }

#endif
