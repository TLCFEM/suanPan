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

#include "Mindlin.h"

#include <Domain/DomainBase.h>
#include <Material/Material.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

Mindlin::IntegrationPoint::SectionIntegrationPoint::SectionIntegrationPoint(const double E, const double F, unique_ptr<Material>&& M)
    : eccentricity(E)
    , factor(F)
    , p_material(std::move(M)) {}

Mindlin::IntegrationPoint::SectionIntegrationPoint::SectionIntegrationPoint(const SectionIntegrationPoint& old_obj)
    : eccentricity(old_obj.eccentricity)
    , factor(old_obj.factor)
    , p_material(old_obj.p_material->unique_copy()) {}

Mindlin::IntegrationPoint::IntegrationPoint(vec&& C)
    : coor(std::move(C))
    , strain_mat(3, p_size, fill::zeros) {}

Mindlin::Mindlin(const unsigned T, uvec&& NT, const unsigned MT, const double TH, const unsigned IPN)
    : MaterialElement2D(T, p_node, p_dof, std::move(NT), uvec{MT}, false, {Node::DOF::U3, Node::DOF::UR1, Node::DOF::UR2})
    , thickness(TH)
    , num_section_ip(IPN) {}

int Mindlin::initialize(const shared_ptr<DomainBase>& D) {
    auto& mat_proto = D->get<Material>(material_tag(0));

    const auto ele_coor = get_coordinate(2);

    auto& mat_stiff = mat_proto->get_initial_stiffness();

    const auto shear_modulus = mat_proto->get(Material::Parameter::SHEAR);
    if(suanpan::approx_equal(shear_modulus, 0.)) {
        suanpan_error("A zero shear modulus is detected.\n");
        return SUANPAN_FAIL;
    }

    // reduced integration for the Kirchhoff constraint
    vec t_vec(2, fill::zeros);
    const auto n = suanpan::shape::quad(t_vec, 0);
    auto pn = suanpan::shape::quad(t_vec, 1);
    mat jacob = pn * ele_coor;
    mat pn_pxy = solve(jacob, pn);
    mat penalty_mat(2, p_size, fill::zeros);
    for(auto I = 0u; I < p_node; ++I) {
        penalty_mat(0, I * p_dof) = pn_pxy(1, I);
        penalty_mat(1, I * p_dof) = pn_pxy(0, I);
        penalty_mat(0, I * p_dof + 1u) = -(penalty_mat(1, I * p_dof + 2u) = n(I));
    }
    initial_stiffness = penalty_stiffness = 10. / 3. * shear_modulus * thickness * det(jacob) * penalty_mat.t() * penalty_mat;

    const IntegrationPlan plan(2, 2, IntegrationPlan::Type::GAUSS);
    const IntegrationPlan sec_plan(1, num_section_ip, IntegrationPlan::Type::GAUSS);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        int_pt.emplace_back(vec{plan(I, 0), plan(I, 1)});

        pn = suanpan::shape::quad(int_pt.back().coor, 1);
        jacob = pn * ele_coor;
        pn_pxy = solve(jacob, pn);
        const auto det_jacob = det(jacob);

        auto& strain_mat = int_pt.back().strain_mat;
        for(unsigned J{0}, K{1}, L{2}; J < p_node; ++J, K += p_dof, L += p_dof) {
            strain_mat(2, K) = -(strain_mat(0, L) = pn_pxy(0, J));
            strain_mat(1, K) = -(strain_mat(2, L) = pn_pxy(1, J));
        }

        auto& current_ip = int_pt.back().sec_int_pt;
        current_ip.clear();
        current_ip.reserve(num_section_ip);
        for(unsigned J{0}; J < num_section_ip; ++J) {
            const auto t_eccentricity = .5 * sec_plan(J, 0) * thickness;
            current_ip.emplace_back(t_eccentricity, .5 * thickness * sec_plan(J, 1) * plan(I, 2) * det_jacob, mat_proto->unique_copy());
            initial_stiffness += t_eccentricity * t_eccentricity * current_ip.back().factor * strain_mat.t() * mat_stiff * strain_mat;
        }
    }

    trial_stiffness = current_stiffness = initial_stiffness;

    if(const auto density = mat_proto->get_density(); density > 0.) {
        const auto mass_per_area = density * thickness;
        const auto rotary_inertia = mass_per_area * thickness * thickness / 12.;
        const vec plate_inertia{mass_per_area, rotary_inertia, rotary_inertia};
        initial_mass.zeros(p_size, p_size);
        for(unsigned I{0}; I < int_pt.size(); ++I) {
            const auto& t_coor = int_pt[I].coor;
            const auto n = suanpan::shape::quad(t_coor, 0);
            const auto weight = plan(I, 2) * det(suanpan::shape::quad(t_coor, 1) * ele_coor);
            for(unsigned J{0}; J < p_node; ++J)
                for(unsigned K{0}; K < p_node; ++K) {
                    const auto factor = weight * n(J) * n(K);
                    for(unsigned L{0}; L < p_dof; ++L) initial_mass(J * p_dof + L, K * p_dof + L) += factor * plate_inertia(L);
                }
        }
        ConstantMass(this);
    }

    body_force.zeros(p_size, p_dof);
    for(unsigned I{0}; I < int_pt.size(); ++I) {
        const auto& t_coor = int_pt[I].coor;
        const auto n = suanpan::shape::quad(t_coor, 0);
        const auto weight = thickness * plan(I, 2) * det(suanpan::shape::quad(t_coor, 1) * ele_coor);
        for(unsigned J{0}; J < p_node; ++J) body_force(J * p_dof, 0) += weight * n(J);
    }

    return SUANPAN_SUCCESS;
}

int Mindlin::update_status() {
    const auto trial_disp = get_trial_displacement();

    trial_resistance = (trial_stiffness = penalty_stiffness) * trial_disp;
    for(const auto& I : int_pt) {
        const vec p_strain = I.strain_mat * trial_disp;
        for(const auto& J : I.sec_int_pt) {
            if(J.p_material->update_trial_status(J.eccentricity * p_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;
            trial_stiffness += J.eccentricity * J.eccentricity * J.factor * I.strain_mat.t() * J.p_material->get_trial_stiffness() * I.strain_mat;
            trial_resistance += J.eccentricity * J.factor * I.strain_mat.t() * J.p_material->get_trial_stress();
        }
    }

    return SUANPAN_SUCCESS;
}

int Mindlin::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.p_material->commit_status();
    return code;
}

int Mindlin::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.p_material->clear_status();
    return code;
}

int Mindlin::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.p_material->reset_status();
    return code;
}

std::vector<vec> Mindlin::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) suanpan::append_to(data, J.p_material->record(P));
    return data;
}

void Mindlin::print() {
    suanpan_info("A Mindlin plate element connects:", node_encoding);
}

#ifdef SUANPAN_VTK
#include <vtkQuad.h>

vtkSmartPointer<vtkCell> Mindlin::GetCell() const { return vtkSmartPointer<vtkQuad>::New(); }

mat Mindlin::GetData(const OutputType P) {
    const auto remap = [&](vec&& in) {
        mat data(6, p_node, fill::zeros);
        data.rows(2, 4) = reshape(in, p_dof, p_node);
        return data;
    };

    if(OutputType::A == P) return remap(get_current_acceleration());
    if(OutputType::V == P) return remap(get_current_velocity());
    if(OutputType::U == P) return remap(get_current_displacement());

    mat int_coor(static_cast<uword>(int_pt.size()), 2);
    mat int_data(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        vec sum(6, fill::zeros);
        auto weight = 0.;
        for(const auto& J : int_pt[I].sec_int_pt)
            if(const auto t_data = J.p_material->record(P); !t_data.empty()) {
                auto sample = t_data[0];
                sum += J.factor * sample.resize(6);
                weight += J.factor;
            }
        if(weight > 0.) int_data.col(I) = sum / weight;
        int_coor.row(I) = int_pt[I].coor.t();
    }

    return suanpan::extrapolation::quad(int_coor, int_data, p_node, 1);
}

mat Mindlin::GetDeformation(const double amplifier) { return join_cols(get_coordinate(2).t(), amplifier * reshape(get_current_displacement(), p_dof, p_node).eval().row(0)); }

#endif
