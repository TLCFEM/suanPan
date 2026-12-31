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

#include "PCPE4UC.h"

#include <Domain/DomainBase.h>
#include <Element/Utility/MatrixModifier.hpp>
#include <Material/Material2D/Material2D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>
#include <Toolbox/tensor.h>

PCPE4UC::IntegrationPoint::IntegrationPoint(vec&& C, const double W, unique_ptr<Material>&& M)
    : coor(std::move(C))
    , weight(W)
    , m_material(std::move(M))
    , strain_mat(3, m_size, fill::zeros) {}

PCPE4UC::PCPE4UC(const unsigned T, uvec&& N, const unsigned MS, const unsigned MF, const double AL, const double NN)
    : MaterialElement2D(T, m_node, m_dof, std::move(N), uvec{MS, MF}, false, {Node::DOF::U1, Node::DOF::U2})
    , alpha(AL)
    , porosity(NN) {}

int PCPE4UC::initialize(const shared_ptr<DomainBase>& D) {
    auto& s_mat = D->get<Material>(material_tag(0));
    auto& f_mat = D->get<Material>(material_tag(1));

    // validate material type
    if(PlaneType::E != s_mat->get_plane_type()) {
        suanpan_error("Only plane strain material for solid phase is supported.\n");
        return SUANPAN_FAIL;
    }
    if(MaterialType::DS != f_mat->get_material_type()) {
        suanpan_error("Only isotropic fluid phase is supported.\n");
        return SUANPAN_FAIL;
    }

    // validate bulk modulus
    const auto ks = s_mat->get(Material::Parameter::BULK);
    const auto kf = f_mat->get(Material::Parameter::BULK);

    if(!std::isfinite(ks) || ks <= 0. || !std::isfinite(kf) || kf <= 0.) {
        suanpan_error("Positive bulk moduli are required.\n");
        return SUANPAN_FAIL;
    }

    // validate physical parameters
    if(!std::isfinite(porosity) || porosity <= 0. || porosity >= 1.) {
        suanpan_error("Porosity must be in the range (0, 1).\n");
        return SUANPAN_FAIL;
    }
    if(!std::isfinite(alpha) || alpha < porosity || alpha > 1.) {
        suanpan_error("Alpha must be in the range [porosity, 1].\n");
        return SUANPAN_FAIL;
    }

    const auto denominator = porosity * ks + (alpha - porosity) * kf;
    if(!std::isfinite(denominator) || denominator <= 0.) {
        suanpan_error("An invalid Biot modulus denominator is detected.\n");
        return SUANPAN_FAIL;
    }

    q = ks * kf / denominator;
    if(!std::isfinite(q) || q <= 0.) {
        suanpan_error("A positive Biot modulus is required.\n");
        return SUANPAN_FAIL;
    }

    const auto s_rho = s_mat->get_density();
    const auto f_rho = f_mat->get_density();
    if(!std::isfinite(s_rho) || s_rho < 0. || !std::isfinite(f_rho) || f_rho < 0.) {
        suanpan_error("Non-negative phase densities are required.\n");
        return SUANPAN_FAIL;
    }

    const auto total_density = (1. - porosity) * s_rho + porosity * f_rho;
    if(!std::isfinite(total_density) || total_density <= 0.) {
        suanpan_error("A positive total phase density is required.\n");
        return SUANPAN_FAIL;
    }

    const auto ele_coor = get_coordinate(2);

    access::rw(characteristic_length) = sqrt(suanpan::geometry::shoelace(ele_coor));

    auto& ini_stiffness = s_mat->get_initial_stiffness();

    const IntegrationPlan plan(2, 2, IntegrationPlan::Type::GAUSS);

    meta_k.zeros(m_size, m_size);
    initial_stiffness.zeros(m_size, m_size);
    body_force.zeros(m_size, 2);

    mat meta_a(m_node, m_node, fill::zeros);

    int_pt.clear();
    int_pt.reserve(plan.n_rows);
    for(auto I = 0u; I < plan.n_rows; ++I) {
        vec t_vec = plan.coor(I).t();
        const auto n = compute_shape_function(t_vec, Order::FUN);
        const auto pn = compute_shape_function(t_vec, Order::DER);
        const mat jacob = pn * ele_coor;
        const mat pn_pxy = solve(jacob, pn);
        auto& c_pt = int_pt.emplace_back(std::move(t_vec), plan.weight(I) * det(jacob), s_mat->unique_copy());

        suanpan::body_force::assemble(body_force, c_pt.weight * n, 2);
        for(auto J = 0u; J < m_node; ++J) {
            const auto K = m_dof * J, L = K + 1;
            c_pt.strain_mat(0, K) = c_pt.strain_mat(2, L) = pn_pxy(0, J);
            c_pt.strain_mat(2, K) = c_pt.strain_mat(1, L) = pn_pxy(1, J);
        }

        initial_stiffness += c_pt.weight * c_pt.strain_mat.t() * ini_stiffness * c_pt.strain_mat;
        meta_a += c_pt.weight * n.t() * n;
        meta_k += c_pt.weight * q * alpha * alpha * c_pt.strain_mat.head_rows(2).t() * ones(2, 2) * c_pt.strain_mat.head_rows(2);
    }
    trial_stiffness = current_stiffness = initial_stiffness += meta_k;

    const uvec s_dof_a{0, 2, 4, 6};
    const uvec s_dof_b{1, 3, 5, 7};
    initial_mass.zeros(m_size, m_size);
    initial_mass(s_dof_a, s_dof_a) = total_density * meta_a;
    initial_mass(s_dof_b, s_dof_b) = initial_mass(s_dof_a, s_dof_a);
    ConstantMass(this);

    return SUANPAN_SUCCESS;
}

int PCPE4UC::update_status() {
    const auto t_disp = get_trial_displacement();

    trial_stiffness = meta_k;
    trial_resistance = meta_k * t_disp;

    for(const auto& I : int_pt) {
        if(I.m_material->update_trial_status(I.strain_mat * t_disp) != SUANPAN_SUCCESS) return SUANPAN_FAIL;

        trial_stiffness += I.weight * I.strain_mat.t() * I.m_material->get_trial_stiffness() * I.strain_mat;
        trial_resistance += I.weight * I.strain_mat.t() * I.m_material->get_trial_stress();
    }

    return SUANPAN_SUCCESS;
}

int PCPE4UC::commit_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->commit_status();
    return code;
}

int PCPE4UC::clear_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->clear_status();
    return code;
}

int PCPE4UC::reset_status() {
    auto code = 0;
    for(const auto& I : int_pt) code += I.m_material->reset_status();
    return code;
}

mat PCPE4UC::compute_shape_function(const mat& coordinate, const Order order) const { return suanpan::shape::quad(coordinate, order, m_node); }

std::vector<vec> PCPE4UC::record(const OutputType P) const {
    std::vector<vec> data;

    if(P == OutputType::PP) {
        const auto t_disp = get_current_displacement();
        for(const auto& I : int_pt) data.emplace_back(1, fill::value(-alpha * q * suanpan::tensor::trace<2>(I.strain_mat * t_disp)));
    }
    else
        for(const auto& I : int_pt) suanpan::append_to(data, I.m_material->record(P));

    return data;
}

void PCPE4UC::print() {
    suanpan_info("A four-node membrane element (PCPE4UC).\n");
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

vtkSmartPointer<vtkCell> PCPE4UC::GetCell() const { return vtkSmartPointer<vtkQuad>::New(); }

mat PCPE4UC::GetData(const OutputType P) {
    if(OutputType::A == P) return reshape(get_current_acceleration(), m_dof, m_node);
    if(OutputType::V == P) return reshape(get_current_velocity(), m_dof, m_node);
    if(OutputType::U == P) return reshape(get_current_displacement(), m_dof, m_node);

    const auto t_disp = get_current_displacement();

    mat A(static_cast<uword>(int_pt.size()), 4);
    mat B(6, static_cast<uword>(int_pt.size()), fill::zeros);

    for(uword I{0}; I < int_pt.size(); ++I) {
        if(OutputType::PP == P) B(0, I) = -alpha * q * suanpan::tensor::trace<2>(int_pt[I].strain_mat * t_disp);
        else if(auto C = int_pt[I].m_material->record(P); !C.empty()) B.col(I) = C[0].resize(6);
        A.row(I) = suanpan::interpolation::linear(int_pt[I].coor);
    }

    mat data(m_node, 4);

    data.row(0) = suanpan::interpolation::linear(-1., -1.);
    data.row(1) = suanpan::interpolation::linear(1., -1.);
    data.row(2) = suanpan::interpolation::linear(1., 1.);
    data.row(3) = suanpan::interpolation::linear(-1., 1.);

    return (data * solve(A, B.t())).t();
}

mat PCPE4UC::GetDeformation(const double amplifier) { return get_coordinate(2).t() + amplifier * reshape(get_current_displacement(), m_dof, m_node); }

#endif
