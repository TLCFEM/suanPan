/*******************************************************************************
 * Copyright (C) 2017-2026 Theodore Chang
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

#include "GCMQ.h"

#include <Domain/DomainBase.h>
#include <Material/Material2D/Material2D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>
#include <Toolbox/tensor.h>

mat GCMQ::form_transformation(const mat& jacobian) {
    mat trans_mat(3, 3);

    trans_mat(0, 0) = jacobian(0, 0) * jacobian(0, 0);
    trans_mat(1, 0) = jacobian(0, 1) * jacobian(0, 1);
    trans_mat(2, 0) = jacobian(0, 0) * jacobian(0, 1);

    trans_mat(0, 1) = jacobian(1, 0) * jacobian(1, 0);
    trans_mat(1, 1) = jacobian(1, 1) * jacobian(1, 1);
    trans_mat(2, 1) = jacobian(1, 0) * jacobian(1, 1);

    trans_mat(0, 2) = 2. * jacobian(0, 0) * jacobian(1, 0);
    trans_mat(1, 2) = 2. * jacobian(1, 0) * jacobian(1, 1);
    trans_mat(2, 2) = jacobian(0, 0) * jacobian(1, 1) + jacobian(0, 1) * jacobian(1, 0);

    trans_mat *= det(jacobian);

    return trans_mat;
}

mat GCMQ::form_enhanced_strain(const vec& coor) {
    mat poly(3, enhanced_mode, fill::zeros);

    auto &X = coor(0), &Y = coor(1);

    // Mode 1: quadratic normal (dilatational) mode.
    if constexpr(1u <= enhanced_mode) {
        poly(0, 0) = 3. * X * X - 1.;
        poly(1, 0) = 3. * Y * Y - 1.;
    }
    // Mode 2: quadratic shear mode.
    if constexpr(2u <= enhanced_mode) poly(2, 1) = (X + Y) * (X - Y);
    // Mode 3: quadratic shear mode complementary to mode 2, so that the two
    // modes span both x- and y-quadratic shear terms, keeping the element
    // frame invariant. It is zero mean over the parent element.
    if constexpr(3u <= enhanced_mode) poly(2, 2) = X * X + Y * Y - 2. / 3.;

    return poly;
}

int GCMQ::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    access::rw(mat_stiffness) = material_proto->get_initial_stiffness();

    if(PlaneType::E == material_proto->get_plane_type()) suanpan::hacker(thickness) = 1.;

    const auto ele_coor = get_coordinate(2);

    access::rw(characteristic_length) = sqrt(suanpan::geometry::shoelace(ele_coor));

    access::rw(iso_mapping) = trans(mapping * ele_coor);
    // clang-format off
    const IntegrationPlan plan(2, scheme == 'I' ? 2 : 3, scheme == 'I' ? IntegrationPlan::Type::IRONS : scheme == 'L' ? IntegrationPlan::Type::LOBATTO : IntegrationPlan::Type::GAUSS);
    // clang-format on
    const auto diff_coor = form_diff_coor(ele_coor);

    const auto jacob_trans = form_transformation(suanpan::shape::quad(vec{0., 0.}, 1) * ele_coor);

    mat H(local_size, local_size, fill::zeros), HTT(local_size, local_size, fill::zeros);

    N.zeros(local_size, m_size);
    M.zeros(local_size, enhanced_mode);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);
    for(unsigned I{0}; I < plan.n_rows; ++I) {
        const auto &X = plan(I, 0), &Y = plan(I, 1);

        vec t_vec{X, Y};
        const auto pn = compute_shape_function(t_vec, 1);
        const mat jacob = pn * ele_coor;
        const auto weight = plan(I, 2) * thickness;
        auto& c_pt = int_pt.emplace_back(std::move(t_vec), det(jacob) * weight, material_proto->unique_copy());

        c_pt.poly_stress = suanpan::shape::stress12(iso_mapping * form_stress_mode(X, Y));
        c_pt.poly_strain = solve(mat_stiffness, c_pt.poly_stress);

        M += weight * c_pt.poly_stress.t() * jacob_trans * form_enhanced_strain(c_pt.coor);
        N += c_pt.factor * c_pt.poly_stress.t() * form_displacement_dn(solve(jacob, pn), solve(jacob, form_drilling_dn(c_pt.coor, diff_coor)));
        H += c_pt.factor * c_pt.poly_stress.t() * c_pt.poly_strain;
        HTT += c_pt.factor * c_pt.poly_strain.t() * mat_stiffness * c_pt.poly_strain;
    }

    HT = trans(H);

    if(!solve(NT, H, N) || !solve(MT, H, M)) {
        suanpan_error("Element {} fails to initialize and is disabled.\n", get_tag());
        return SUANPAN_FAIL;
    }

    const mat ENT = HTT * NT, EMT = HTT * MT;

    trial_stiffness = current_stiffness = initial_stiffness = NT.t() * (ENT - EMT * (trial_viz = current_viz = initial_viz = solve(MT.t() * EMT, MT.t() * ENT)));

    pre_disp.zeros(m_size);

    trial_vif = current_vif.zeros(enhanced_mode);
    trial_zeta = current_zeta.zeros(enhanced_mode);
    trial_beta = current_beta.zeros(local_size);
    trial_alpha = current_alpha.zeros(local_size);

    form_mass(material_proto->get_density(), diff_coor);

    form_body_force(diff_coor);

    return SUANPAN_SUCCESS;
}

int GCMQ::update_status() {
    vec incre_disp = -pre_disp;
    incre_disp += pre_disp = get_incre_displacement();

    const vec incre_zeta = -trial_viz * incre_disp - trial_vif;

    trial_zeta += incre_zeta;
    trial_beta += NT * incre_disp + MT * incre_zeta;

    vec local_stress(local_size, fill::zeros);
    mat local_stiffness(local_size, local_size, fill::zeros);
    for(const auto& t_pt : int_pt) {
        if(t_pt.m_material->update_trial_status(t_pt.poly_strain * trial_beta) != SUANPAN_SUCCESS) return SUANPAN_FAIL;
        local_stress += t_pt.factor * t_pt.poly_strain.t() * t_pt.m_material->get_trial_stress();
        local_stiffness += t_pt.factor * t_pt.poly_strain.t() * t_pt.m_material->get_trial_stiffness() * t_pt.poly_strain;
    }

    const mat ENT = local_stiffness * NT, EMT = local_stiffness * MT, V = MT.t() * EMT;

    trial_alpha = solve(HT, local_stress);

    if(!solve(trial_vif, V, M.t() * trial_alpha)) return SUANPAN_FAIL;
    trial_resistance = N.t() * trial_alpha - NT.t() * EMT * trial_vif;

    if(!solve(trial_viz, V, MT.t() * ENT)) return SUANPAN_FAIL;
    trial_stiffness = NT.t() * (ENT - EMT * trial_viz);

    return SUANPAN_SUCCESS;
}

int GCMQ::commit_status() {
    current_zeta = trial_zeta;
    current_beta = trial_beta;
    current_alpha = trial_alpha;
    current_vif = trial_vif;
    current_viz = trial_viz;

    pre_disp.zeros();

    return SGCMQ::commit_status();
}

int GCMQ::clear_status() {
    trial_zeta = current_zeta.zeros();
    trial_beta = current_beta.zeros();
    trial_alpha = current_alpha.zeros();
    trial_vif = current_vif.zeros();

    pre_disp.zeros();

    current_viz = trial_viz = initial_viz;

    return SGCMQ::clear_status();
}

int GCMQ::reset_status() {
    trial_zeta = current_zeta;
    trial_beta = current_beta;
    trial_alpha = current_alpha;
    trial_vif = current_vif;
    trial_viz = current_viz;

    pre_disp.zeros();

    return SGCMQ::reset_status();
}

mat GCMQ::compute_shape_function(const mat& coordinate, const unsigned order) const { return suanpan::shape::quad(coordinate, order, m_node); }

std::vector<vec> GCMQ::record(const OutputType P) const {
    std::vector<vec> data;

    const auto remap = [](vec&& in) {
        vec out(6, fill::zeros);
        out(uvec{0, 1, 3}) = in;
        return out;
    };

    if(P == OutputType::S)
        for(const auto& I : int_pt) data.emplace_back(remap(I.poly_stress * current_alpha));
    else if(P == OutputType::E)
        for(const auto& I : int_pt) data.emplace_back(remap(I.poly_strain * current_beta));
    else if(P == OutputType::PE)
        for(const auto& I : int_pt) data.emplace_back(remap(I.poly_strain * current_beta - solve(mat_stiffness, I.poly_stress * current_alpha)));
    else if(P == OutputType::SP)
        for(const auto& I : int_pt) data.emplace_back(suanpan::transform::stress::principal(I.poly_stress * current_alpha));
    else if(P == OutputType::EP)
        for(const auto& I : int_pt) data.emplace_back(suanpan::transform::strain::principal(I.poly_strain * current_beta));
    else if(P == OutputType::PEP)
        for(const auto& I : int_pt) data.emplace_back(suanpan::transform::strain::principal(I.poly_strain * current_beta - solve(mat_stiffness, I.poly_stress * current_alpha)));
    else
        for(const auto& I : int_pt) suanpan::append_to(data, I.m_material->record(P));

    return data;
}

void GCMQ::print() {
    suanpan_info("A GCMQ mixed quadrilateral element connecting nodes:", node_encoding);
    if(!is_initialized()) return;
    suanpan_info("Material Response:\n");
    for(size_t I = 0; I < int_pt.size(); ++I) {
        suanpan_info("IP {}:\t", I + 1);
        suanpan_info(int_pt[I].coor);
        int_pt[I].m_material->print();
    }
    suanpan_info("Element Response:\n");
    for(size_t I = 0; I < int_pt.size(); ++I) {
        suanpan_info("IP {}:\t", I + 1);
        suanpan_info(int_pt[I].coor);
        suanpan_info("Strain:", vec{int_pt[I].poly_strain * current_beta});
        suanpan_info("Stress:", vec{int_pt[I].poly_stress * current_alpha});
    }
}

#ifdef SUANPAN_VTK
#include <vtkQuad.h>

mat GCMQ::GetData(const OutputType P) {
    const auto remap = [&](vec&& in) {
        mat data(6, m_node, fill::zeros);
        data.rows(uvec{0, 1, 5}) = reshape(in, m_dof, m_node);
        return data;
    };

    if(OutputType::A == P) return remap(get_current_acceleration());
    if(OutputType::V == P) return remap(get_current_velocity());
    if(OutputType::U == P) return remap(get_current_displacement());

    if(OutputType::S == P) {
        mat t_stress(6, m_node, fill::zeros);
        t_stress(uvec{0, 1, 3}, uvec{0}) = suanpan::shape::stress12(iso_mapping * form_stress_mode(-1., -1.)) * current_alpha;
        t_stress(uvec{0, 1, 3}, uvec{1}) = suanpan::shape::stress12(iso_mapping * form_stress_mode(1., -1.)) * current_alpha;
        t_stress(uvec{0, 1, 3}, uvec{2}) = suanpan::shape::stress12(iso_mapping * form_stress_mode(1., 1.)) * current_alpha;
        t_stress(uvec{0, 1, 3}, uvec{3}) = suanpan::shape::stress12(iso_mapping * form_stress_mode(-1., 1.)) * current_alpha;
        return t_stress;
    }
    if(OutputType::E == P) {
        mat t_strain(6, m_node, fill::zeros);
        t_strain(uvec{0, 1, 3}, uvec{0}) = solve(mat_stiffness, suanpan::shape::stress12(iso_mapping * form_stress_mode(-1., -1.)) * current_beta);
        t_strain(uvec{0, 1, 3}, uvec{1}) = solve(mat_stiffness, suanpan::shape::stress12(iso_mapping * form_stress_mode(1., -1.)) * current_beta);
        t_strain(uvec{0, 1, 3}, uvec{2}) = solve(mat_stiffness, suanpan::shape::stress12(iso_mapping * form_stress_mode(1., 1.)) * current_beta);
        t_strain(uvec{0, 1, 3}, uvec{3}) = solve(mat_stiffness, suanpan::shape::stress12(iso_mapping * form_stress_mode(-1., 1.)) * current_beta);
        return t_strain;
    }

    mat A(static_cast<uword>(int_pt.size()), 9);
    mat B(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        if(auto C = int_pt[I].m_material->record(P); !C.empty()) B.col(I) = C[0].resize(6);
        A.row(I) = suanpan::interpolation::quadratic(int_pt[I].coor);
    }

    mat data(m_node, 9);

    data.row(0) = suanpan::interpolation::quadratic(-1., -1.);
    data.row(1) = suanpan::interpolation::quadratic(1., -1.);
    data.row(2) = suanpan::interpolation::quadratic(1., 1.);
    data.row(3) = suanpan::interpolation::quadratic(-1., 1.);

    return (data * solve(A, B.t())).t();
}

#endif
