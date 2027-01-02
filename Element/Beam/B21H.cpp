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

#include "B21H.h"

#include <Domain/DomainBase.h>
#include <Element/Utility/IntegrationPoint.h>
#include <Section/Section.h>
#include <Toolbox/IntegrationPlan.h>

B21H::IntegrationPoint::IntegrationPoint(const double C, const double W, unique_ptr<Section>&& M)
    : coor(C)
    , weight(W)
    , b_section(std::move(M))
    , strain_mat(2, 3, fill::zeros) {
    strain_mat(0, 0) = 1.;
    strain_mat(1, 1) = 3. * coor - 1.;
    strain_mat(1, 2) = 3. * coor + 1.;
}

B21H::B21H(const unsigned T, uvec&& N, const unsigned S, const double L, const bool F)
    : SectionElement2D(T, b_node, b_dof, std::move(N), uvec{S}, F)
    , hinge_length(L > .5 ? .5 : L)
    , b_trans(F ? std::make_unique<B2DC>() : std::make_unique<B2DL>()) {}

int B21H::initialize(const shared_ptr<DomainBase>& D) {
    auto& section_proto = D->get<Section>(section_tag(0));

    b_trans->set_element_ptr(this);

    access::rw(length) = b_trans->get_length();

    const auto elastic_length = 1. - 2. * hinge_length;

    // build up the elastic interior
    const IntegrationPlan elastic_plan(1, 2, IntegrationPlan::Type::GAUSS);
    elastic_int_pt.clear();
    elastic_int_pt.reserve(elastic_plan.n_rows);
    for(unsigned I{0}; I < elastic_plan.n_rows; ++I) elastic_int_pt.emplace_back(elastic_plan(I, 0) * elastic_length, elastic_plan.weight(I) * elastic_length / 2., section_proto->unique_copy());

    int_pt.clear();
    int_pt.reserve(4);
    int_pt.emplace_back(-1., .25 * hinge_length, section_proto->unique_copy());
    int_pt.emplace_back(4. / 3. * hinge_length - 1., .75 * hinge_length, section_proto->unique_copy());
    int_pt.emplace_back(1. - 4. / 3. * hinge_length, .75 * hinge_length, section_proto->unique_copy());
    int_pt.emplace_back(1., .25 * hinge_length, section_proto->unique_copy());

    const auto& elastic_section_stiffness = section_proto->get_initial_stiffness();
    // elastic part will be reused in computation
    elastic_local_stiffness.zeros(3, 3);
    for(auto& I : elastic_int_pt) elastic_local_stiffness += I.strain_mat.t() * elastic_section_stiffness * I.strain_mat * I.weight / length;

    auto local_stiffness = elastic_local_stiffness;
    for(auto& I : int_pt) local_stiffness += I.strain_mat.t() * I.b_section->get_initial_stiffness() * I.strain_mat * I.weight / length;
    trial_stiffness = current_stiffness = initial_stiffness = b_trans->to_global_stiffness_mat(local_stiffness);

    if(const auto linear_density = section_proto->get_linear_density(); linear_density > 0.) trial_mass = current_mass = initial_mass = b_trans->to_global_mass_mat(linear_density);

    return SUANPAN_SUCCESS;
}

int B21H::update_status() {
    b_trans->update_status();

    const auto local_deformation = b_trans->to_local_vec(get_trial_displacement());

    auto local_stiffness = elastic_local_stiffness;
    vec local_resistance = elastic_local_stiffness * local_deformation;
    for(const auto& I : int_pt) {
        if(SUANPAN_SUCCESS != I.b_section->update_trial_status(I.strain_mat * local_deformation / length)) return SUANPAN_FAIL;
        local_stiffness += I.strain_mat.t() * I.b_section->get_trial_stiffness() * I.strain_mat * I.weight / length;
        local_resistance += I.strain_mat.t() * I.b_section->get_trial_resistance() * I.weight;
    }

    // Interior sections supply recorder data even though their stiffness is constant.
    for(const auto& I : elastic_int_pt)
        if(SUANPAN_SUCCESS != I.b_section->update_trial_status(I.strain_mat * local_deformation / length)) return SUANPAN_FAIL;

    trial_stiffness = b_trans->to_global_stiffness_mat(local_stiffness);
    trial_resistance = b_trans->to_global_vec(local_resistance);

    if(nlgeom) trial_geometry = b_trans->to_global_geometry_mat(local_resistance);

    return SUANPAN_SUCCESS;
}

int B21H::commit_status() {
    b_trans->commit_status();

    const auto code = suanpan::element::commit(int_pt, &IntegrationPoint::b_section);
    return code + suanpan::element::commit(elastic_int_pt, &IntegrationPoint::b_section);
}

int B21H::clear_status() {
    b_trans->clear_status();

    const auto code = suanpan::element::clear(int_pt, &IntegrationPoint::b_section);
    return code + suanpan::element::clear(elastic_int_pt, &IntegrationPoint::b_section);
}

int B21H::reset_status() {
    b_trans->reset_status();

    const auto code = suanpan::element::reset(int_pt, &IntegrationPoint::b_section);
    return code + suanpan::element::reset(elastic_int_pt, &IntegrationPoint::b_section);
}

std::vector<vec> B21H::record(const OutputType P) const {
    std::vector<vec> data;
    suanpan::append_to(data, int_pt[0].b_section->record(P));
    suanpan::append_to(data, int_pt[1].b_section->record(P));
    for(const auto& I : elastic_int_pt) suanpan::append_to(data, I.b_section->record(P));
    suanpan::append_to(data, int_pt[2].b_section->record(P));
    suanpan::append_to(data, int_pt[3].b_section->record(P));
    return data;
}

void B21H::print() {
    suanpan_info("A 2D beam element with lumped end plasticity (hinges){}", nlgeom ? " and corotational formulation.\n" : ".\n");
    suanpan_info("The plastic hinge length is: {:.3f}.\n", hinge_length);
    suanpan_info("The element connects nodes:", node_encoding);
    if(!is_initialized()) return;
    suanpan_info("Section:\n");
    auto J = 1;
    for(const auto& I : int_pt) {
        suanpan_info("IP {}: ", J++);
        I.b_section->print();
    }
}

#ifdef SUANPAN_VTK
#include <vtkLine.h>

vtkSmartPointer<vtkCell> B21H::GetCell() const { return vtkSmartPointer<vtkLine>::New(); }

mat B21H::GetData(const OutputType P) {
    const auto remap = [&](vec&& in) {
        mat data(6, b_node, fill::zeros);
        data.rows(uvec{0, 1, 5}) = reshape(in, b_dof, b_node);
        return data;
    };

    if(OutputType::A == P) return remap(get_current_acceleration());
    if(OutputType::V == P) return remap(get_current_velocity());
    if(OutputType::U == P) return remap(get_current_displacement());

    vec low, high;
    if(const auto t_data = int_pt.front().b_section->record(P); !t_data.empty()) low = t_data[0];
    if(const auto t_data = int_pt.back().b_section->record(P); !t_data.empty()) high = t_data[0];

    mat data(6, b_node);
    data.col(0) = low.resize(6);
    data.col(1) = high.resize(6);

    return data;
}

mat B21H::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement(), b_dof, b_node).eval().head_rows(2); }

#endif
