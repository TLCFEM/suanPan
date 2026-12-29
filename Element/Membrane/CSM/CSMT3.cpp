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

#include "CSMT3.h"

#include <Domain/DomainBase.h>
#include <Material/Material2D/Material2D.h>
#include <Toolbox/shape.h>

const uvec CSMT3::t_dof{0, 1, 3, 4, 6, 7};
const uvec CSMT3::r_dof{2, 5, 8};

CSMT3::IntegrationPoint::IntegrationPoint(rowvec&& C, const double W, unique_ptr<Material>&& M)
    : coor(std::move(C))
    , weight(W)
    , m_material(std::move(M)) {}

CSMT3::CSMT3(const unsigned T, uvec&& NT, const unsigned MT, const double TH, const double L)
    : MaterialElement2D(T, m_node, m_dof, std::move(NT), uvec{MT}, false, {Node::DOF::U1, Node::DOF::U2, Node::DOF::UR3})
    , thickness(TH) { access::rw(characteristic_length) = L; }

int CSMT3::initialize(const shared_ptr<DomainBase>& D) {
    auto& material_proto = D->get<Material>(material_tag(0));

    auto elastic_modulus = material_proto->get(Material::Parameter::ELASTIC);
    auto poissons_ratio = material_proto->get(Material::Parameter::POISSON);

    if(PlaneType::E == material_proto->get_plane_type()) {
        suanpan::hacker(thickness) = 1.;
        elastic_modulus /= 1. - poissons_ratio * poissons_ratio;
        poissons_ratio /= 1. - poissons_ratio;
    }

    mat ele_coor(m_node, m_node);
    ele_coor.col(0).fill(1.);
    ele_coor.cols(1, 2) = get_coordinate(2);

    access::rw(area) = .5 * det(ele_coor);
    if(characteristic_length < 0.) access::rw(characteristic_length) = sqrt(area);

    const mat inv_coor = inv(ele_coor);
    // const mat pn_pxy = inv_coor.rows(1, 2);
    /* partial derivatives of shape functions
     * should be constant for constant strain triangle
     * [ pn1px pn2px pn3px ]
     * [ pn1py pn2py pn3py ]
     */

    const auto& t_size = t_dof.n_elem;
    const auto& r_size = r_dof.n_elem;

    mat l_p(3, t_size, fill::zeros), j_p(1, t_size, fill::zeros), j_q(2, r_size, fill::zeros);

    const auto& j_s = j_p;

    for(unsigned J{0}, K{0}, L{1}; J < m_node; ++J, K += 2, L += 2) {
        // \mathbold{L}\mathbold{\phi}_\mathbold{u}
        // l_p(0, K) = l_p(2, L) = pn_pxy(0, J);
        // l_p(2, K) = l_p(1, L) = pn_pxy(1, J);

        // \mathbold{J}\mathbold{\phi}_\mathbold{u}
        // j_p(0, K) = -pn_pxy(1, J);
        // j_p(0, L) = pn_pxy(0, J);

        // \mathbold{J}\mathbold{\phi}_\mathbold{\theta}
        // j_q(0, J) = pn_pxy(1, J);
        // j_q(1, J) = -pn_pxy(0, J);

        // \mathbold{J}\mathbold{\phi}_\mathbold{\mu}
        // j_s(0, K) = -pn_pxy(1, J);
        // j_s(0, L) = pn_pxy(0, J);

        j_q(1, J) = -(j_p(0, L) = l_p(0, K) = l_p(2, L) = inv_coor(1, J));
        j_p(0, K) = -(j_q(0, J) = l_p(2, K) = l_p(1, L) = inv_coor(2, J));
    }

    j_p *= .5;
    j_q *= .5;

    const mat phi_a = eye(3, 3), phi_b = inv(material_proto->get_initial_stiffness());

    const auto t_factor = area * thickness;

    const mat E2 = t_factor * phi_b.t() * material_proto->get_initial_stiffness() * phi_b;
    const mat H1 = -2. * t_factor * j_p.t() * j_s;
    const mat H2 = t_factor * l_p.t() * phi_a;
    const mat H5 = t_factor * phi_b.t() * phi_a;

    int_pt.clear();
    int_pt.reserve(3);
    int_pt.emplace_back(mean(ele_coor.rows(uvec{1, 2})), t_factor / 3., material_proto->unique_copy());
    int_pt.emplace_back(mean(ele_coor.rows(uvec{2, 0})), t_factor / 3., material_proto->unique_copy());
    int_pt.emplace_back(mean(ele_coor.rows(uvec{0, 1})), t_factor / 3., material_proto->unique_copy());

    mat E1(t_size, t_size, fill::zeros), H3(r_size, t_size, fill::zeros), H4(t_size, t_size, fill::zeros);

    for(auto& I : int_pt) {
        I.m_couple = std::make_unique<IsotropicCouple>(elastic_modulus, poissons_ratio, characteristic_length);
        I.m_couple->initialize(D);

        const rowvec n = I.coor * inv_coor;

        mat phi_s(2, t_size, fill::zeros);

        const auto& phi_q = n;
        const auto& phi_r = phi_s;

        for(unsigned J{0}, K{0}, L{1}; J < m_node; ++J, K += 2, L += 2)
            // \mathbold{\phi}_\mathbold{\theta}
            // phi_q(0, J) = n(J);

            // \mathbold{\phi}_\mathbold{\mu}
            // phi_s(0, K) = n(J);
            // phi_s(1, L) = n(J);

            phi_s(0, K) = phi_s(1, L) = n(J);

        E1 += I.weight * phi_r.t() * I.m_couple->get_initial_stiffness() * phi_r;
        H3 += 2. * I.weight * (phi_q.t() * j_s - j_q.t() * phi_s);
        H4 += I.weight * phi_r.t() * phi_s;

        I.b1 = phi_b;
        I.b2 = I.b3 = phi_r;
    }

    const mat T1 = solve(H5.t(), H2.t());
    const mat T2 = solve(H4.t(), H1.t());
    const mat T3 = solve(H4.t(), H3.t());

    initial_stiffness.set_size(m_size, m_size);
    initial_stiffness(t_dof, t_dof) = T1.t() * E2 * T1 + T2.t() * E1 * T2;
    initial_stiffness(t_dof, r_dof) = T2.t() * E1 * T3;
    initial_stiffness(r_dof, t_dof) = T3.t() * E1 * T2;
    initial_stiffness(r_dof, r_dof) = T3.t() * E1 * T3;

    trial_stiffness = current_stiffness = initial_stiffness;

    for(auto& I : int_pt) {
        I.b1 *= T1;
        I.b2 *= T2;
        I.b3 *= T3;
    }

    if(const auto t_density = material_proto->get_density(); t_density > 0.) {
        initial_mass.zeros(m_size, m_size);
        mat t_mass(m_node, m_node, fill::ones);
        t_mass.diag().fill(2.);
        t_mass *= t_density * thickness * area / 12.;
        for(auto J = 0u, L = 0u; J < m_node; ++J, L += m_dof)
            for(auto K = 0u, M = 0u; K < m_node; ++K, M += m_dof) {
                initial_mass(L, M) = t_mass(J, K);
                initial_mass(L + 1, M + 1) = t_mass(J, K);
            }
        ConstantMass(this);
    }

    body_force.zeros(m_size, m_dof);
    for(auto J = 0u, L = 0u; J < m_node; ++J, L += m_dof) {
        body_force(L, 0) = thickness * area / 3.;
        body_force(L + 1, 1) = thickness * area / 3.;
    }

    return SUANPAN_SUCCESS;
}

int CSMT3::update_status() {
    const auto t_disp = get_trial_displacement();

    trial_stiffness.zeros(m_size, m_size);
    trial_resistance.zeros(m_size);

    for(const auto& I : int_pt) {
        if(SUANPAN_SUCCESS != I.m_material->update_trial_status(I.b1 * t_disp(t_dof))) return SUANPAN_FAIL;
        if(SUANPAN_SUCCESS != I.m_couple->update_trial_status(I.b2 * t_disp(t_dof) + I.b3 * t_disp(r_dof))) return SUANPAN_FAIL;

        trial_stiffness(t_dof, t_dof) += I.weight * I.b1.t() * I.m_material->get_trial_stiffness() * I.b1 + I.weight * I.b2.t() * I.m_couple->get_trial_stiffness() * I.b2;
        trial_stiffness(t_dof, r_dof) += I.weight * I.b2.t() * I.m_couple->get_trial_stiffness() * I.b3;
        trial_stiffness(r_dof, t_dof) += I.weight * I.b3.t() * I.m_couple->get_trial_stiffness() * I.b2;
        trial_stiffness(r_dof, r_dof) += I.weight * I.b3.t() * I.m_couple->get_trial_stiffness() * I.b3;

        trial_resistance(t_dof) += I.weight * I.b1.t() * I.m_material->get_trial_stress() + I.weight * I.b2.t() * I.m_couple->get_trial_moment();
        trial_resistance(r_dof) += I.weight * I.b3.t() * I.m_couple->get_trial_moment();
    }

    return SUANPAN_SUCCESS;
}

int CSMT3::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->commit_status() + I.m_couple->commit_status();
    return code;
}

int CSMT3::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->clear_status() + I.m_couple->clear_status();
    return code;
}

int CSMT3::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->reset_status() + I.m_couple->reset_status();
    return code;
}

std::vector<vec> CSMT3::record(const OutputType P) const {
    std::vector<vec> data;
    for(const auto& I : int_pt) suanpan::append_to(data, I.m_material->record(P));
    return data;
}

void CSMT3::print() {
    suanpan_info("CSMT3 element connects:", node_encoding);
    if(!is_initialized()) return;
    suanpan_info("Material:\n");
    for(const auto& I : int_pt) I.m_material->print();
}

#ifdef SUANPAN_VTK
#include <vtkTriangle.h>

vtkSmartPointer<vtkCell> CSMT3::GetCell() const { return vtkSmartPointer<vtkTriangle>::New(); }

mat CSMT3::GetData(const OutputType P) {
    const auto remap = [&](vec&& in) {
        mat data(6, m_node, fill::zeros);
        data.rows(uvec{0, 1, 5}) = reshape(in, m_dof, m_node);
        return data;
    };

    if(OutputType::A == P) return remap(get_current_acceleration());
    if(OutputType::V == P) return remap(get_current_velocity());
    if(OutputType::U == P) return remap(get_current_displacement());

    mat int_coor(static_cast<uword>(int_pt.size()), 2);
    mat int_data(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        if(auto C = int_pt[I].m_material->record(P); !C.empty()) int_data.col(I) = C[0].resize(6);
        int_coor.row(I) = int_pt[I].coor;
    }

    return suanpan::extrapolation::triangle(int_coor, int_data, get_coordinate(2));
}

mat CSMT3::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement(), m_dof, m_node).eval().head_rows(2); }

#endif
