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

#include "S4.h"

#include <Domain/DomainBase.h>
#include <Material/Material.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>

S4::IntegrationPoint::SectionIntegrationPoint::SectionIntegrationPoint(const double E, const double F, unique_ptr<Material>&& M)
    : eccentricity(E)
    , factor(F)
    , s_material(std::move(M)) {}

S4::IntegrationPoint::SectionIntegrationPoint::SectionIntegrationPoint(const SectionIntegrationPoint& old_obj)
    : eccentricity(old_obj.eccentricity)
    , factor(old_obj.factor)
    , s_material(old_obj.s_material == nullptr ? nullptr : old_obj.s_material->unique_copy()) {}

S4::IntegrationPoint::IntegrationPoint(vec&& C)
    : coor(std::move(C))
    , BM(3, s_size / 2, fill::zeros)
    , BP(3, s_size / 2, fill::zeros) {}

S4::S4(const unsigned T, uvec&& N, const unsigned M, const double TH, const bool NL)
    : ShellBase(T, s_node, s_dof, std::move(N), uvec{M}, NL, {Node::DOF::U1, Node::DOF::U2, Node::DOF::U3, Node::DOF::UR1, Node::DOF::UR2, Node::DOF::UR3})
    , thickness(TH) {}

mat S4::form_drilling_n(const vec& coor, const vec& lxy) {
    mat poly(2, 12, fill::zeros);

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

int S4::initialize(const shared_ptr<DomainBase>& D) {
    auto& mat_proto = D->get<Material>(material_tag(0));

    direction_cosine();

    const auto ele_coor = get_local_coordinate();

    const auto LX1 = ele_coor(1, 1) - ele_coor(0, 1);
    const auto LX2 = ele_coor(2, 1) - ele_coor(1, 1);
    const auto LX3 = ele_coor(3, 1) - ele_coor(2, 1);
    const auto LX4 = ele_coor(0, 1) - ele_coor(3, 1);
    const auto LY1 = ele_coor(0, 0) - ele_coor(1, 0);
    const auto LY2 = ele_coor(1, 0) - ele_coor(2, 0);
    const auto LY3 = ele_coor(2, 0) - ele_coor(3, 0);
    const auto LY4 = ele_coor(3, 0) - ele_coor(0, 0);

    auto& mat_stiff = mat_proto->get_initial_stiffness();

    // Mindlin plate
    // check if proper shear modulus is available
    // not very vital as for multiplier any large value can be chosen
    const auto shear_modulus = mat_proto->get(Material::Parameter::SHEAR);
    if(suanpan::approx_equal(shear_modulus, 0.)) {
        suanpan_error("A zero shear modulus is detected.\n");
        return SUANPAN_FAIL;
    };

    // reduced integration for the Kirchhoff constraint
    vec t_vec(2, fill::zeros);
    const auto n = suanpan::shape::quad(t_vec, 0);
    auto pn = suanpan::shape::quad(t_vec, 1);
    mat jacob = pn * ele_coor, pn_pxy = solve(jacob, pn);
    mat penalty_mat(2, 3u * s_node, fill::zeros);
    for(unsigned I{0}, J{0}; I < 4; ++I, J += 3) {
        penalty_mat(0, J) = pn_pxy(1, I);
        penalty_mat(1, J) = pn_pxy(0, I);
        penalty_mat(0, J + 1u) = -(penalty_mat(1, J + 2u) = n(I));
    }
    auto p_stiffness = penalty_stiffness = 10. / 3. * shear_modulus * thickness * det(jacob) * penalty_mat.t() * penalty_mat;

    // in-plane
    const IntegrationPlan m_plan(2, 2, IntegrationPlan::Type::GAUSS);
    // along thickness
    const IntegrationPlan t_plan(1, 3, IntegrationPlan::Type::GAUSS);

    mat pnt(2, 8);
    mat::fixed<12, 12> m_stiffness(fill::zeros), mp_stiffness(fill::zeros), pm_stiffness(fill::zeros);

    int_pt.clear();
    int_pt.reserve(m_plan.n_rows);
    for(unsigned I{0}; I < m_plan.n_rows; ++I) {
        auto& m_ip = int_pt.emplace_back(vec{m_plan(I, 0), m_plan(I, 1)});

        pn = suanpan::shape::quad(m_ip.coor, 1);
        jacob = pn * ele_coor;
        pn_pxy = solve(jacob, pn);
        const auto det_jacob = det(jacob);

        const auto X = 2. * m_plan(I, 0);
        const auto Y = 2. * m_plan(I, 1);

        const auto AA = m_plan(I, 0) + 1.;
        const auto BB = m_plan(I, 0) - 1.;
        const auto CC = m_plan(I, 1) + 1.;
        const auto DD = m_plan(I, 1) - 1.;

        pnt(0, 0) = DD * (LX4 * CC - LX1 * X);
        pnt(0, 1) = DD * (LX2 * CC + LX1 * X);
        pnt(0, 2) = CC * (LX3 * X - LX2 * DD);
        pnt(0, 3) = -CC * (LX3 * X + LX4 * DD);
        pnt(0, 4) = DD * (LY4 * CC - LY1 * X);
        pnt(0, 5) = DD * (LY2 * CC + LY1 * X);
        pnt(0, 6) = CC * (LY3 * X - LY2 * DD);
        pnt(0, 7) = -CC * (LY3 * X + LY4 * DD);
        pnt(1, 0) = BB * (LX4 * Y - LX1 * AA);
        pnt(1, 1) = AA * (LX1 * BB + LX2 * Y);
        pnt(1, 2) = AA * (LX3 * BB - LX2 * Y);
        pnt(1, 3) = -BB * (LX3 * AA + LX4 * Y);
        pnt(1, 4) = BB * (LY4 * Y - LY1 * AA);
        pnt(1, 5) = AA * (LY1 * BB + LY2 * Y);
        pnt(1, 6) = AA * (LY3 * BB - LY2 * Y);
        pnt(1, 7) = -BB * (LY3 * AA + LY4 * Y);

        const mat pnt_pxy = solve(jacob, pnt / 16.);

        for(unsigned J = 0, K = 0, L = 1, M = 2, N = 4; J < s_node; ++J, K += 3, L += 3, M += 3, ++N) {
            m_ip.BP(2, L) = -(m_ip.BP(0, M) = m_ip.BM(0, K) = m_ip.BM(2, L) = pn_pxy(0, J));
            m_ip.BP(1, L) = -(m_ip.BP(2, M) = m_ip.BM(2, K) = m_ip.BM(1, L) = pn_pxy(1, J));
            m_ip.BM(0, M) = pnt_pxy(0, J);
            m_ip.BM(1, M) = pnt_pxy(1, N);
            m_ip.BM(2, M) = pnt_pxy(0, N) + pnt_pxy(1, J);
        }

        auto& s_ip = m_ip.sec_int_pt;
        s_ip.clear();
        s_ip.reserve(t_plan.n_rows);
        for(unsigned J{0}; J < t_plan.n_rows; ++J) {
            const auto t_eccentricity = .5 * t_plan(J, 0) * thickness;
            s_ip.emplace_back(t_eccentricity, .5 * thickness * t_plan(J, 1) * m_plan(I, 2) * det_jacob, mat_proto->unique_copy());
            m_stiffness += m_ip.BM.t() * mat_stiff * m_ip.BM * s_ip.back().factor;
            p_stiffness += m_ip.BP.t() * mat_stiff * m_ip.BP * s_ip.back().factor * t_eccentricity * t_eccentricity;
            mp_stiffness += m_ip.BM.t() * mat_stiff * m_ip.BP * s_ip.back().factor * t_eccentricity;
            pm_stiffness += m_ip.BP.t() * mat_stiff * m_ip.BM * s_ip.back().factor * t_eccentricity;
        }
    }

    transform_from_local_to_global(initial_stiffness = reshuffle(m_stiffness, p_stiffness, mp_stiffness, pm_stiffness));
    trial_stiffness = current_stiffness = initial_stiffness;

    const vec diff_coor{LX1, LX2, LX3, LX4, LY1, LY2, LY3, LY4};
    const IntegrationPlan plate_mass_plan(2, 3, IntegrationPlan::Type::GAUSS);
    const IntegrationPlan membrane_mass_plan(2, 3, IntegrationPlan::Type::GAUSS);

    if(const auto density = mat_proto->get_density(); density > 0.) {
        const auto mass_per_area = density * thickness;
        const auto rotary_inertia = mass_per_area * thickness * thickness / 12.;

        mat membrane_mass(12, 12, fill::zeros), plate_mass(12, 12, fill::zeros);

        for(unsigned I{0}; I < membrane_mass_plan.n_rows; ++I) {
            const vec t_coor = membrane_mass_plan.coor(I).t();
            const auto n = suanpan::shape::quad(t_coor, 0);
            const mat jacob = suanpan::shape::quad(t_coor, 1) * ele_coor;
            mat membrane_n = form_drilling_n(t_coor, diff_coor);
            for(unsigned J{0}; J < s_node; ++J) {
                const auto base = 3u * J;
                membrane_n(0, base) = membrane_n(1, base + 1u) = n(J);
            }
            membrane_mass += mass_per_area * membrane_mass_plan.weight(I) * det(jacob) * membrane_n.t() * membrane_n;
        }

        const vec plate_inertia{mass_per_area, rotary_inertia, rotary_inertia};
        for(unsigned I{0}; I < plate_mass_plan.n_rows; ++I) {
            const vec t_coor{plate_mass_plan(I, 0), plate_mass_plan(I, 1)};
            const auto n = suanpan::shape::quad(t_coor, 0);
            const auto weight = plate_mass_plan(I, 2) * det(suanpan::shape::quad(t_coor, 1) * ele_coor);
            for(unsigned J{0}; J < s_node; ++J)
                for(unsigned K{0}; K < s_node; ++K) {
                    const auto factor = weight * n(J) * n(K);
                    for(unsigned L{0}; L < 3; ++L) plate_mass(J * 3 + L, K * 3 + L) += factor * plate_inertia(L);
                }
        }

        const mat zero_mass(12, 12, fill::zeros);
        transform_from_local_to_global(initial_mass = reshuffle(membrane_mass, plate_mass, zero_mass, zero_mass));
        ConstantMass(this);
    }

    body_force.zeros(s_size, s_dof);
    for(unsigned I{0}; I < membrane_mass_plan.n_rows; ++I) {
        const vec t_coor = membrane_mass_plan.coor(I).t();
        const auto n = suanpan::shape::quad(t_coor, 0);
        const mat jacob = suanpan::shape::quad(t_coor, 1) * ele_coor;
        const mat drilling_n = form_drilling_n(t_coor, diff_coor);
        const auto weight = thickness * membrane_mass_plan.weight(I) * det(jacob);
        for(unsigned J{0}; J < s_node; ++J) {
            const auto base = 3u * J;
            body_force(J * s_dof + m_dof(0), 0) += weight * n(J);
            body_force(J * s_dof + m_dof(1), 1) += weight * n(J);
            body_force(J * s_dof + m_dof(2), 0) += weight * drilling_n(0, base + 2u);
            body_force(J * s_dof + m_dof(2), 1) += weight * drilling_n(1, base + 2u);
        }
    }
    for(unsigned I{0}; I < plate_mass_plan.n_rows; ++I) {
        const vec t_coor{plate_mass_plan(I, 0), plate_mass_plan(I, 1)};
        const auto n = suanpan::shape::quad(t_coor, 0);
        const auto weight = thickness * plate_mass_plan(I, 2) * det(suanpan::shape::quad(t_coor, 1) * ele_coor);
        for(unsigned J{0}; J < s_node; ++J) body_force(J * s_dof + p_dof(0), 2) += weight * n(J);
    }
    transform_body_force_from_local_to_global(body_force);

    return SUANPAN_SUCCESS;
}

int S4::update_status() {
    direction_cosine();

    // separate displacement vector
    const auto g_disp = get_trial_displacement();
    const auto t_disp = transform_from_global_to_local(g_disp);
    vec::fixed<12> m_disp, p_disp;
    for(unsigned I{0}, J{0}; I < s_size; I += s_dof, J += 3) {
        const span t_span(J, J + 2u);
        m_disp(t_span) = t_disp(I + m_dof);
        p_disp(t_span) = t_disp(I + p_dof);
    }

    mat33 t_stiffness;
    mat::fixed<12, 12> m_stiffness(fill::zeros), mp_stiffness(fill::zeros), pm_stiffness(fill::zeros);
    vec3 t_stress;
    vec::fixed<12> m_resistance(fill::zeros);

    auto p_stiffness = penalty_stiffness;
    vec p_resistance = p_stiffness * p_disp;

    for(const auto& I : int_pt) {
        const vec m_strain = I.BM * m_disp, p_strain = I.BP * p_disp;

        for(const auto& J : I.sec_int_pt)
            if(SUANPAN_SUCCESS != J.s_material->update_trial_status(m_strain + J.eccentricity * p_strain)) return SUANPAN_FAIL;

        t_stress.zeros();
        t_stiffness.zeros();
        for(const auto& J : I.sec_int_pt) {
            t_stress += J.factor * J.s_material->get_trial_stress();
            t_stiffness += J.factor * J.s_material->get_trial_stiffness();
        }
        m_resistance += I.BM.t() * t_stress;
        m_stiffness += I.BM.t() * t_stiffness * I.BM;

        t_stress.zeros();
        t_stiffness.zeros();
        for(const auto& J : I.sec_int_pt) {
            t_stress += J.factor * J.eccentricity * J.s_material->get_trial_stress();
            t_stiffness += J.factor * J.eccentricity * J.eccentricity * J.s_material->get_trial_stiffness();
        }
        p_resistance += I.BP.t() * t_stress;
        p_stiffness += I.BP.t() * t_stiffness * I.BP;

        t_stiffness.zeros();
        for(const auto& J : I.sec_int_pt) t_stiffness += J.factor * J.eccentricity * J.s_material->get_trial_stiffness();
        mp_stiffness += I.BM.t() * t_stiffness * I.BP;
        pm_stiffness += I.BP.t() * t_stiffness * I.BM;
    }

    trial_resistance = reshuffle(m_resistance, p_resistance);
    trial_stiffness = reshuffle(m_stiffness, p_stiffness, mp_stiffness, pm_stiffness);

    if(is_nlgeom()) trial_geometry = transform_to_global_geometry(trial_stiffness, trial_resistance, g_disp);

    transform_from_local_to_global(trial_resistance);
    transform_from_local_to_global(trial_stiffness);

    return SUANPAN_SUCCESS;
}

int S4::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.s_material->commit_status();
    return code;
}

int S4::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.s_material->clear_status();
    return code;
}

int S4::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) code += J.s_material->reset_status();
    return code;
}

std::vector<vec> S4::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt)
        for(const auto& J : I.sec_int_pt) suanpan::append_to(data, J.s_material->record(P));
    return data;
}

void S4::print() {
    suanpan_info("A four-node planar shell element using GQ12 for membrane action and Mindlin for plate action.\n");
}

#ifdef SUANPAN_VTK
#include <vtkQuad.h>

vtkSmartPointer<vtkCell> S4::GetCell() const { return vtkSmartPointer<vtkQuad>::New(); }

mat S4::GetData(const OutputType P) {
    if(OutputType::A == P) return reshape(get_current_acceleration(), s_dof, s_node);
    if(OutputType::V == P) return reshape(get_current_velocity(), s_dof, s_node);
    if(OutputType::U == P) return reshape(get_current_displacement(), s_dof, s_node);

    mat int_coor(static_cast<uword>(int_pt.size()), 2);
    mat int_data(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        vec sum(6, fill::zeros);
        auto weight = 0.;
        for(const auto& J : int_pt[I].sec_int_pt)
            if(const auto t_data = J.s_material->record(P); !t_data.empty()) {
                auto sample = t_data[0];
                sum += J.factor * sample.resize(6);
                weight += J.factor;
            }
        if(weight > 0.) int_data.col(I) = sum / weight;
        int_coor.row(I) = int_pt[I].coor.t();
    }

    return suanpan::extrapolation::quad(int_coor, int_data, s_node, 1);
}

mat S4::GetDeformation(const double amplifier) { return get_coordinate(3).t() + amplifier * reshape(get_current_displacement(), s_dof, s_node).eval().head_rows(3); }

#endif
