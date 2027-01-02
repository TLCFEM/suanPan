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

#include "MVLEM.h"

#include <Domain/DomainBase.h>
#include <Element/Utility/IntegrationPoint.h>
#include <Material/Material.h>

MVLEM::Fibre::Fibre(const double B, const double H, const double R)
    : width(B)
    , height(H)
    , c_area(B * H * (1. - R))
    , s_area(B * H * R) {}

MVLEM::MVLEM(const unsigned T, uvec&& NT, const std::vector<double>& B, const std::vector<double>& H, const std::vector<double>& R, uvec&& CRT, uvec&& STT, const unsigned SST, const double CH)
    : MaterialElement1D(T, b_node, b_dof, std::move(NT), join_cols(CRT, STT), false, {Node::DOF::U1, Node::DOF::U2, Node::DOF::UR3})
    , shear_height(CH)
    , shear_spring_tag(SST) {
    axial_spring.reserve(B.size());
    auto width_indicator = 0.;
    for(size_t I = 0; I < B.size(); ++I) {
        axial_spring.emplace_back(B[I], H[I], R[I]);
        width_indicator += B[I];
        total_area += B[I] * H[I];
    }
    width_indicator *= -.5;
    for(size_t I = 0; I < B.size(); ++I) {
        axial_spring[I].eccentricity = width_indicator + .5 * axial_spring[I].width;
        width_indicator += axial_spring[I].width;
    }
}

mat MVLEM::form_stiffness(const double axial, const double coupling, const double bending, const double shear) const {
    mat local(b_size, b_size, fill::zeros);
    local(1, 1) = local(4, 4) = axial / length;
    local(1, 4) = -local(1, 1);
    local(1, 2) = local(4, 5) = coupling / length;
    local(1, 5) = local(2, 4) = -local(1, 2);
    local(2, 2) = local(5, 5) = bending / length;
    local(2, 5) = -local(2, 2);

    const auto stiffness = total_area / length * shear;
    const auto moment_a = shear_height_a * stiffness;
    const auto moment_b = shear_height_b * stiffness;
    local(0, 0) = local(3, 3) = stiffness;
    local(0, 3) = -stiffness;
    local(0, 2) = -moment_a;
    local(2, 3) = moment_a;
    local(0, 5) = moment_b;
    local(3, 5) = -moment_b;
    local(2, 2) += shear_height_a * moment_a;
    local(5, 5) += shear_height_b * moment_b;
    local(2, 5) -= shear_height_b * moment_a;

    return trans_mat.t() * symmatu(local) * trans_mat;
}

int MVLEM::initialize(const shared_ptr<DomainBase>& D) {
    const auto coor = get_coordinate(2);

    // chord vector
    const rowvec pos_diff = coor.row(1) - coor.row(0);
    length = norm(pos_diff);
    if(length == 0.) {
        suanpan_warning("Element {} requires distinct end coordinates.\n", get_tag());
        return SUANPAN_FAIL;
    }
    shear_height_a = shear_height * length;
    shear_height_b = shear_height_a - length;

    trans_mat.zeros(6, 6);
    trans_mat(2, 2) = trans_mat(5, 5) = 1.;
    trans_mat(0, 0) = trans_mat(1, 1) = trans_mat(3, 3) = trans_mat(4, 4) = pos_diff(1) / length;
    trans_mat(0, 1) = trans_mat(3, 4) = -(trans_mat(1, 0) = trans_mat(4, 3) = pos_diff(0) / length);

    const auto total_fibre_num = static_cast<uword>(axial_spring.size());
    for(uword I{0}; I < total_fibre_num; ++I) {
        axial_spring[I].c_material = suanpan::unique_copy(D->get<Material>(material_tag(I)));
        axial_spring[I].s_material = suanpan::unique_copy(D->get<Material>(material_tag(I + total_fibre_num)));
    }

    shear_spring = suanpan::unique_copy(D->get<Material>(shear_spring_tag));
    if(!shear_spring || MaterialType::D1 != shear_spring->get_material_type()) {
        suanpan_warning("Element {} is assigned with an inconsistent material.\n", get_tag());
        return SUANPAN_FAIL;
    }

    // form initial stiffness
    auto axial = 0., coupling = 0., bending = 0.;
    for(const auto& I : axial_spring) {
        const auto stiffness = I.c_material->get_initial_stiffness().at(0) * I.c_area + I.s_material->get_initial_stiffness().at(0) * I.s_area;
        axial += stiffness;
        coupling += stiffness * I.eccentricity;
        bending += stiffness * I.eccentricity * I.eccentricity;
    }

    trial_stiffness = current_stiffness = initial_stiffness = form_stiffness(axial, coupling, bending, shear_spring->get_initial_stiffness().at(0));

    auto mass_density = 0., first_moment = 0., second_moment = 0.;
    for(const auto& I : axial_spring) {
        const auto fibre_mass = I.c_area * I.c_material->get_density() + I.s_area * I.s_material->get_density();
        mass_density += fibre_mass;
        first_moment += fibre_mass * I.eccentricity;
        second_moment += fibre_mass * (I.eccentricity * I.eccentricity + I.width * I.width / 12.);
    }

    if(mass_density > 0.) {
        const auto m0 = mass_density * length / 3., m1 = .5 * m0;
        const auto s0 = first_moment * length / 3., s1 = .5 * s0;
        const auto i0 = second_moment * length / 3., i1 = .5 * i0;

        mat local_mass(6, 6, fill::zeros);

        local_mass(0, 0) = local_mass(3, 3) = m0;
        local_mass(0, 3) = local_mass(3, 0) = m1;
        local_mass(1, 1) = local_mass(4, 4) = m0;
        local_mass(1, 4) = local_mass(4, 1) = m1;
        local_mass(2, 2) = local_mass(5, 5) = i0;
        local_mass(2, 5) = local_mass(5, 2) = i1;
        local_mass(1, 2) = local_mass(2, 1) = local_mass(4, 5) = local_mass(5, 4) = s0;
        local_mass(1, 5) = local_mass(5, 1) = local_mass(4, 2) = local_mass(2, 4) = s1;

        initial_mass = trans_mat.t() * local_mass * trans_mat;
        ConstantMass(this);
    }

    return SUANPAN_SUCCESS;
}

int MVLEM::update_status() {
    // local displacement
    const vec trial_disp = trans_mat * get_trial_displacement();

    vec converter(6, fill::zeros);
    converter(1) = -(converter(4) = 1.);

    auto axial = 0., coupling = 0., bending = 0., force = 0., moment = 0.;
    for(const auto& I : axial_spring) {
        converter(2) = -(converter(5) = I.eccentricity);
        const auto trial_strain = dot(converter, trial_disp) / length;
        if(I.c_material->update_trial_status(trial_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;
        if(I.s_material->update_trial_status(trial_strain) != SUANPAN_SUCCESS) return SUANPAN_FAIL;
        const auto stiffness = I.c_material->get_trial_stiffness().at(0) * I.c_area + I.s_material->get_trial_stiffness().at(0) * I.s_area;
        axial += stiffness;
        coupling += stiffness * I.eccentricity;
        bending += stiffness * I.eccentricity * I.eccentricity;
        const auto t_stress = I.c_material->get_trial_stress().at(0) * I.c_area + I.s_material->get_trial_stress().at(0) * I.s_area;
        force += t_stress;
        moment += t_stress * I.eccentricity;
    }

    converter.zeros();
    converter(3) = -(converter(0) = 1.);
    converter(2) = -shear_height_a;
    converter(5) = shear_height_b;

    if(shear_spring->update_trial_status(dot(converter, trial_disp) / length) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

    trial_resistance.zeros(6);
    trial_resistance(3) = -(trial_resistance(0) = shear_spring->get_trial_stress().at(0) * total_area);
    trial_resistance(1) = -(trial_resistance(4) = force);
    trial_resistance(2) = -shear_height_a * trial_resistance(0) - moment;
    trial_resistance(5) = moment + shear_height_b * trial_resistance(0);

    trial_stiffness = form_stiffness(axial, coupling, bending, shear_spring->get_trial_stiffness().at(0));
    trial_resistance = trans_mat.t() * trial_resistance;

    return SUANPAN_SUCCESS;
}

int MVLEM::commit_status() {
    const auto code = shear_spring->commit_status();
    return code + suanpan::element::commit(axial_spring, &Fibre::c_material, &Fibre::s_material);
}

int MVLEM::clear_status() {
    const auto code = shear_spring->clear_status();
    return code + suanpan::element::clear(axial_spring, &Fibre::c_material, &Fibre::s_material);
}

int MVLEM::reset_status() {
    const auto code = shear_spring->reset_status();
    return code + suanpan::element::reset(axial_spring, &Fibre::c_material, &Fibre::s_material);
}

std::vector<vec> MVLEM::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : axial_spring) {
        suanpan::append_to(data, I.c_material->record(P));
        suanpan::append_to(data, I.s_material->record(P));
    }
    return data;
}

void MVLEM::print() {
    suanpan_info("A MVLEM element connects nodes:", node_encoding);
    if(!is_initialized()) return;
    suanpan_info("Section:\n");
    auto J = 0;
    for(const auto& I : axial_spring) {
        suanpan_info("Fibre {}:\n", ++J);
        suanpan_info("Concrete: ");
        I.c_material->print();
        suanpan_info("Steel: ");
        I.s_material->print();
    }
}

#ifdef SUANPAN_VTK
#include <Element/Visualisation/Planar.h>
#include <vtkLine.h>

vtkSmartPointer<vtkCell> MVLEM::GetCell() const { return vtkSmartPointer<vtkLine>::New(); }

mat MVLEM::GetData(const OutputType P) {
    if(OutputType::A == P) return suanpan::element::expand_planar_dofs(get_current_acceleration());
    if(OutputType::V == P) return suanpan::element::expand_planar_dofs(get_current_velocity());
    if(OutputType::U == P) return suanpan::element::expand_planar_dofs(get_current_displacement());

    // Each fibre carries the same material model through the section, so its
    // contribution is weighted by the corresponding concrete or steel area.
    vec weighted(6, fill::zeros);
    auto weight = 0.;

    const auto accumulate = [&](const unique_ptr<Material>& material, const double area) {
        if(!material || area <= 0.) return;
        if(const auto t_data = material->record(P); !t_data.empty()) {
            auto sample = t_data[0];
            weighted += area * sample.resize(6);
            weight += area;
        }
    };

    for(const auto& I : axial_spring) {
        accumulate(I.c_material, I.c_area);
        accumulate(I.s_material, I.s_area);
    }

    mat data(6, b_node, fill::zeros);
    if(weight > 0.) weighted /= weight;

    // The shear spring acts on the section as a whole, so its stress is not
    // area weighted; it belongs to the transverse shear component.
    if(shear_spring)
        if(const auto t_data = shear_spring->record(P); !t_data.empty()) weighted(3) = t_data[0](0);

    data.col(0) = weighted;
    data.col(1) = weighted;

    return data;
}

mat MVLEM::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement(), b_dof, b_node).eval().head_rows(2); }

#endif
