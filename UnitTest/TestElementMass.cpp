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
/**
 * @file TestElementMass.cpp
 * @brief Tests for the consistent mass and body force of plate, shell and membrane elements.
 *
 * @author tlc
 * @date 29/12/2026
 * @version 0.1.0
 * @addtogroup UnitTest
 * @{
 */

#include "CatchHeader.h"

#include <Domain/Domain.h>
#include <Element/Beam/MVLEM.h>
#include <Element/Cube/C3D20.h>
#include <Element/Cube/C3D8.h>
#include <Element/Cube/Nonlocal/NonlocalC3D8.h>
#include <Element/Cube/PFM/DC3D4.h>
#include <Element/Cube/PFM/DC3D8.h>
#include <Element/Membrane/Axisymmetric/CAX3.h>
#include <Element/Membrane/Axisymmetric/CAX4.h>
#include <Element/Membrane/Axisymmetric/CAX8.h>
#include <Element/Membrane/CSM/CSMQ.h>
#include <Element/Membrane/CSM/CSMQ4.h>
#include <Element/Membrane/CSM/CSMQ8.h>
#include <Element/Membrane/CSM/CSMT3.h>
#include <Element/Membrane/CSM/CSMT6.h>
#include <Element/Membrane/Drilling/GCMQ.h>
#include <Element/Membrane/Drilling/GQ12.h>
#include <Element/Membrane/Nonlocal/NonlocalCP4.h>
#include <Element/Membrane/PFM/DCP3.h>
#include <Element/Membrane/PFM/DCP4.h>
#include <Element/Membrane/Plane/CP4.h>
#include <Element/Membrane/Plane/CP6.h>
#include <Element/Membrane/Plane/CP8.h>
#include <Element/Plate/DKT3.h>
#include <Element/Plate/DKT4.h>
#include <Element/Plate/Mindlin.h>
#include <Element/Shell/DKTS3.h>
#include <Element/Shell/S4.h>
#include <Element/Shell/SGCMS.h>
#include <Material/Material1D/Elastic/Elastic1D.h>
#include <Material/Material2D/Elastic/AxisymmetricElastic.h>
#include <Material/Material2D/Elastic/Elastic2D.h>
#include <Material/Material2D/Wrapper/PlaneStress.h>
#include <Material/Material3D/Elastic/IsotropicElastic3D.h>
#include <Material/Material3D/Nonlocal/NonlocalIsotropicElastic3D.h>
#include <Toolbox/IntegrationPlan.h>
#include <Toolbox/shape.h>
#include <cmath>

namespace {
    constexpr double density = 2.5;
    constexpr double thickness = 0.2;
    constexpr double elastic_modulus = 1E6;
    constexpr double poissons_ratio = 0.3;

    shared_ptr<Domain> make_domain() { return std::make_shared<Domain>(0); }

    void add_material(const shared_ptr<Domain>& D, const double rho = density) {
        auto material = std::make_shared<Elastic2D>(1, elastic_modulus, poissons_ratio, rho);
        REQUIRE(material->initialize(D) == SUANPAN_SUCCESS);
        material->set_initialized(true);
        REQUIRE(D->insert(material));
    }

    void add_material3d(const shared_ptr<Domain>& D, const double rho = density) {
        auto material = std::make_shared<IsotropicElastic3D>(1, elastic_modulus, poissons_ratio, rho);
        REQUIRE(material->initialize(D) == SUANPAN_SUCCESS);
        material->set_initialized(true);
        REQUIRE(D->insert(material));
    }

    void add_nonlocal_material2d(const shared_ptr<Domain>& D, const double rho = density) {
        auto base = std::make_shared<NonlocalIsotropicElastic3D>(2, elastic_modulus, poissons_ratio, 1E3, 2., 1., 1., NonlocalIsotropicElastic3D::EnergyType::TOTAL, rho);
        REQUIRE(base->initialize(D) == SUANPAN_SUCCESS);
        base->set_initialized(true);
        REQUIRE(D->insert(base));

        auto material = std::make_shared<PlaneStress>(1, 2, 1);
        REQUIRE(material->initialize_base(D) == SUANPAN_SUCCESS);
        REQUIRE(material->initialize(D) == SUANPAN_SUCCESS);
        material->set_initialized(true);
        REQUIRE(D->insert(material));
    }

    void add_nonlocal_material3d(const shared_ptr<Domain>& D, const double rho = density) {
        auto material = std::make_shared<NonlocalIsotropicElastic3D>(1, elastic_modulus, poissons_ratio, 1E3, 2., 1., 1., NonlocalIsotropicElastic3D::EnergyType::TOTAL, rho);
        REQUIRE(material->initialize(D) == SUANPAN_SUCCESS);
        material->set_initialized(true);
        REQUIRE(D->insert(material));
    }

    void add_nodes(const shared_ptr<Domain>& D, const std::vector<vec>& coor) {
        auto tag = 1u;
        for(const auto& I : coor) REQUIRE(D->insert(std::make_shared<Node>(tag++, vec(I))));
    }

    template<typename T> void prepare(T& element, const shared_ptr<Domain>& D) {
        REQUIRE(element.initialize_base(D) == SUANPAN_SUCCESS);
        REQUIRE(element.initialize(D) == SUANPAN_SUCCESS);
    }

    void check_plate_dof(const Element& element, const shared_ptr<Domain>& D) {
        const std::vector<Node::DOF> expected{Node::DOF::U3, Node::DOF::UR1, Node::DOF::UR2};
        CHECK(element.get_dof_identifier() == expected);
        CHECK(D->get<Node>(1u)->validate_dof(expected));
    }

    uvec dof_index(const unsigned n_node, const unsigned n_dof, const unsigned dof) {
        uvec index(n_node);
        for(unsigned I{0}; I < n_node; ++I) index(I) = I * n_dof + dof;
        return index;
    }

    void check_symmetry(const mat& M) { CHECK(norm(M - M.t()) <= 1E-12 * std::max(1., norm(M))); }

    void check_positive_semidefinite(const mat& M) { CHECK(eig_sym(M).min() >= -1E-10 * std::max(1., norm(M))); }

    void check_close(const mat& A, const mat& B, const double tolerance, const std::string& label) {
        INFO(label);
        REQUIRE(A.n_rows == B.n_rows);
        REQUIRE(A.n_cols == B.n_cols);
        CHECK(norm(A - B) <= tolerance * std::max(1., norm(B)));
    }

    void check_zero(const double value) { CHECK(std::abs(value) <= 1E-12); }

    // consistent mass of a three-node triangle of area A
    mat triangle_mass(const double scale, const double area) {
        mat M(3, 3, fill::ones);
        M.diag().fill(2.);
        return M * (scale * area / 12.);
    }

    // consistent mass of a bilinear parallelogram of area A
    mat quad_mass(const double scale, const double area) {
        mat M{{4., 2., 1., 2.}, {2., 4., 2., 1.}, {1., 2., 4., 2.}, {2., 1., 2., 4.}};
        return M * (scale * area / 36.);
    }

    // consistent mass of a linear tetrahedron of volume V
    mat tetra_mass(const double scale, const double volume) {
        mat M(4, 4, fill::ones);
        M.diag().fill(2.);
        return M * (scale * volume / 20.);
    }

    // consistent mass of a unit cube with trilinear hexahedral shape functions
    mat unit_cube_mass(const double scale) {
        const std::vector<std::array<int, 3>> node_bits{{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}}};

        mat M(8, 8);
        for(unsigned I{0}; I < 8; ++I)
            for(unsigned J{0}; J < 8; ++J) {
                auto factor{1.};
                for(unsigned K{0}; K < 3; ++K) factor *= node_bits[I][K] == node_bits[J][K] ? 2. : 1.;
                M(I, J) = factor;
            }
        return M * (scale / 216.);
    }

    vec form_body_force(Element& element, const unsigned dof) {
        vec load(element.get_dof_number(), fill::zeros);
        load(dof) = 1.;
        return element.update_body_force(load);
    }

    mat local_frame(const std::vector<vec>& coor) {
        const vec e0 = normalise(coor[1] - coor[0]);
        const vec e2 = normalise(cross(coor[1] - coor[0], coor[2] - coor[0]));
        const vec e1 = cross(e2, e0);

        mat R(3, 3);
        R.col(0) = e0;
        R.col(1) = e1;
        R.col(2) = e2;
        return R;
    }

    vec uniform_translation(const uword n_node, const uword n_dof, const uword dof) {
        vec field(n_node * n_dof, fill::zeros);
        for(uword I{0}; I < n_node; ++I) field(I * n_dof + dof) = 1.;
        return field;
    }

    vec uniform_rotation(const uword n_node, const uword n_dof, const vec& axis) {
        vec field(n_node * n_dof, fill::zeros);
        for(uword I{0}; I < n_node; ++I) field(span(I * n_dof + 3, I * n_dof + 5)) = axis;
        return field;
    }

    vec rigid_rotation(const std::vector<vec>& coor, const vec& axis, const vec& origin) {
        vec field(6u * static_cast<uword>(coor.size()), fill::zeros);
        for(uword I{0}, J{0}; J < field.n_elem; ++I, J += 6u) {
            field(span(J, J + 2)) = cross(axis, coor[I] - origin);
            field(span(J + 3, J + 5)) = axis;
        }
        return field;
    }

    vec rotational_body_force_sum(const vec& load, const unsigned n_node) {
        vec sum(3, fill::zeros);
        for(unsigned I{0}; I < n_node; ++I) sum += load(span(6 * I + 3, 6 * I + 5));
        return sum;
    }

    double rotational_body_force_norm(const vec& load, const unsigned n_node) {
        auto total = 0.;
        for(unsigned I{0}; I < n_node; ++I) total += norm(load(span(6 * I + 3, 6 * I + 5)));
        return total;
    }

    void check_planar_body_force(const vec& load, const unsigned n_node, const unsigned direction) {
        REQUIRE(load.n_elem == uword{6} * n_node);

        double squared[6]{}, sum_theta_z{0.};
        for(unsigned I{0}; I < n_node; ++I) {
            for(unsigned K{0}; K < 6u; ++K) squared[K] += load(uword{6} * I + K) * load(uword{6} * I + K);
            sum_theta_z += load(uword{6} * I + 5);
        }

        for(unsigned K{0}; K < 5u; ++K)
            if(K != direction) check_zero(std::sqrt(squared[K]));
        if(direction < 2) {
            CHECK(std::sqrt(squared[5]) > 1E-8);
            check_zero(sum_theta_z);
        }
        else check_zero(std::sqrt(squared[5]));
    }

    mat flat_quad_drilling_mass() {
        mat M{{1., -.25, -.5, -.25}, {-.25, 1., -.25, -.5}, {-.5, -.25, 1., -.25}, {-.25, -.5, -.25, 1.}};
        return M *= 1. / 360.;
    }

    void check_close_vec(const vec& A, const vec& B, const double tolerance, const std::string& label) {
        INFO(label);
        REQUIRE(A.n_elem == B.n_elem);
        CHECK(norm(A - B) <= tolerance * std::max(1., norm(B)));
    }

    std::vector<vec> quad_nodes(const unsigned n_node, const bool distorted = false) {
        std::vector<vec> coor = distorted ? std::vector<vec>{vec{0., 0., 0.}, vec{2., 0., 0.}, vec{1.5, 1., 0.}, vec{.5, 1., 0.}} : std::vector<vec>{vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}};
        for(auto I{4u}; I < n_node; ++I) coor.emplace_back(.5 * (coor[I - 4u] + coor[(I - 4u + 1u) % 4u]));
        return coor;
    }

    mat quad_reference_mass(const std::vector<vec>& coor, const unsigned n_node, const double scale) {
        mat ele_coor(n_node, 2);
        for(unsigned I{0}; I < n_node; ++I) {
            ele_coor(I, 0) = coor[I](0);
            ele_coor(I, 1) = coor[I](1);
        }

        const IntegrationPlan plan(2, 3, IntegrationPlan::Type::GAUSS);

        mat M(n_node, n_node, fill::zeros);
        for(unsigned I{0}; I < plan.n_rows; ++I) {
            const vec t_vec = plan.coor(I).t();
            const auto n = suanpan::shape::quad<Order::FUN>(t_vec, n_node);
            const auto weight = scale * plan.weight(I) * det(suanpan::shape::quad<Order::DER>(t_vec, n_node) * ele_coor);
            M += weight * n.t() * n;
        }
        return M;
    }

    vec quad_reference_body_force(const std::vector<vec>& coor, const unsigned n_node, const double thickness) {
        mat ele_coor(n_node, 2);
        for(unsigned I{0}; I < n_node; ++I) {
            ele_coor(I, 0) = coor[I](0);
            ele_coor(I, 1) = coor[I](1);
        }

        const IntegrationPlan plan(2, 3, IntegrationPlan::Type::GAUSS);

        vec f(n_node, fill::zeros);
        for(unsigned I{0}; I < plan.n_rows; ++I) {
            const vec t_vec = plan.coor(I).t();
            const auto n = suanpan::shape::quad<Order::FUN>(t_vec, n_node);
            const auto weight = thickness * plan.weight(I) * det(suanpan::shape::quad<Order::DER>(t_vec, n_node) * ele_coor);
            for(unsigned J{0}; J < n_node; ++J) f(J) += weight * n(J);
        }
        return f;
    }

    std::pair<mat, vec> triangle6_reference(const std::vector<vec>& coor, const double density, const double thickness) {
        mat ele_coor(6, 6);
        ele_coor.col(0).fill(1.);
        for(unsigned I{0}; I < 6; ++I) {
            ele_coor(I, 1) = coor[I](0);
            ele_coor(I, 2) = coor[I](1);
        }
        ele_coor.col(3) = ele_coor.col(1) % ele_coor.col(2);
        ele_coor.col(4) = square(ele_coor.col(1));
        ele_coor.col(5) = square(ele_coor.col(2));

        const mat inv_coor = inv(ele_coor);
        const auto area = .5 * std::abs(det(ele_coor(span(0, 2), span(0, 2))));
        const IntegrationPlan plan(2, 5, IntegrationPlan::Type::TRIANGLE);

        mat M(6, 6, fill::zeros);
        vec f(6, fill::zeros);
        for(unsigned I{0}; I < plan.n_rows; ++I) {
            vec t_vec(2);
            for(unsigned J{0}; J < 2; ++J) t_vec(J) = coor[0](J) * plan(I, 0) + coor[1](J) * plan(I, 1) + coor[2](J) * plan(I, 2);
            const rowvec n = suanpan::shape::triangle<Order::FUN>(t_vec) * inv_coor;
            const auto weight = area * plan.weight(I);
            M += density * thickness * weight * n.t() * n;
            f += thickness * weight * n.t();
        }
        return {M, f};
    }

    void check_translation_mass(const mat& M, const unsigned n_node, const mat& reference, const double total_mass, const std::string& label) {
        INFO(label);
        REQUIRE(M.n_rows == 3 * n_node);
        REQUIRE(M.n_cols == 3 * n_node);
        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto x = dof_index(n_node, 3, 0);
        const auto y = dof_index(n_node, 3, 1);
        const auto r = dof_index(n_node, 3, 2);

        check_close(M(x, x), reference, 1E-12, "U1 block");
        check_close(M(y, y), reference, 1E-12, "U2 block");
        check_zero(norm(M(x, y)));
        check_zero(norm(M(x, r)));
        check_zero(norm(M(y, r)));
        check_zero(norm(M(r, r)));

        const auto ux = uniform_translation(n_node, 3, 0);
        CHECK(dot(ux, M * ux) == Approx(total_mass));
    }

    void check_translation_body_force(Element& element, const unsigned n_node, const vec& reference, const double total_load, const std::string& label) {
        INFO(label);
        const auto x = dof_index(n_node, 3, 0);
        const auto y = dof_index(n_node, 3, 1);
        const auto r = dof_index(n_node, 3, 2);

        const auto fx = form_body_force(element, 0);
        const auto fy = form_body_force(element, 1);
        const auto fr = form_body_force(element, 2);
        REQUIRE(fx.n_elem == 3 * n_node);
        REQUIRE(fy.n_elem == 3 * n_node);
        REQUIRE(fr.n_elem == 3 * n_node);

        check_close_vec(fx(x), reference, 1E-12, "x force");
        check_close_vec(fy(y), reference, 1E-12, "y force");
        check_zero(norm(fx(y)));
        check_zero(norm(fx(r)));
        check_zero(norm(fy(x)));
        check_zero(norm(fy(r)));
        check_zero(norm(fr));
        CHECK(accu(fx(x)) == Approx(total_load));
        CHECK(accu(fy(y)) == Approx(total_load));
    }

    void check_drilling_body_force(Element& element, const unsigned n_node, const vec& reference, const double total_load, const std::string& label) {
        INFO(label);
        const auto x = dof_index(n_node, 3, 0);
        const auto y = dof_index(n_node, 3, 1);
        const auto r = dof_index(n_node, 3, 2);

        const auto fx = form_body_force(element, 0);
        const auto fy = form_body_force(element, 1);
        const auto fr = form_body_force(element, 2);
        REQUIRE(fx.n_elem == 3 * n_node);
        REQUIRE(fy.n_elem == 3 * n_node);
        REQUIRE(fr.n_elem == 3 * n_node);

        check_close_vec(fx(x), reference, 1E-12, "x translation force");
        check_close_vec(fy(y), reference, 1E-12, "y translation force");
        check_zero(norm(fx(y)));
        check_zero(norm(fy(x)));
        check_zero(norm(fr));
        CHECK(accu(fx(x)) == Approx(total_load));
        CHECK(accu(fy(y)) == Approx(total_load));
        CHECK(std::abs(accu(fx(r))) <= 1E-12);
        CHECK(std::abs(accu(fy(r))) <= 1E-12);
        CHECK(norm(fx(r)) > 1E-6);
        CHECK(norm(fy(r)) > 1E-6);
    }

    template<typename E> void check_quad_membrane_mass_and_force(E& element, const shared_ptr<Domain>& D, const std::vector<vec>& coor, const unsigned n_node, const double area, const std::string& label) {
        prepare(element, D);
        const auto ref_mass = quad_reference_mass(coor, n_node, density * thickness);
        const auto ref_force = quad_reference_body_force(coor, n_node, thickness);
        check_translation_mass(element.get_initial_mass(), n_node, ref_mass, density * thickness * area, label + " mass");
        check_translation_body_force(element, n_node, ref_force, thickness * area, label + " body force");
    }

    template<typename E> void check_drilling_quad_mass_and_force(E& element, const shared_ptr<Domain>& D, const std::vector<vec>& coor, const double area, const std::string& label) {
        prepare(element, D);
        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 12);
        REQUIRE(M.n_cols == 12);
        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto x = dof_index(4, 3, 0);
        const auto y = dof_index(4, 3, 1);
        const auto r = dof_index(4, 3, 2);
        const auto ref_mass = quad_reference_mass(coor, 4, density * thickness);
        const auto ref_force = quad_reference_body_force(coor, 4, thickness);

        check_close(M(x, x), ref_mass, 1E-12, "U1 block");
        check_close(M(y, y), ref_mass, 1E-12, "U2 block");
        check_zero(norm(M(x, y)));
        CHECK(norm(M(x, r)) > 1E-6);
        CHECK(norm(M(y, r)) > 1E-6);
        CHECK(norm(M(r, r)) > 1E-6);

        const auto ux = uniform_translation(4, 3, 0);
        const auto uy = uniform_translation(4, 3, 1);
        const auto ur = uniform_translation(4, 3, 2);
        CHECK(dot(ux, M * ux) == Approx(density * thickness * area));
        CHECK(dot(uy, M * uy) == Approx(density * thickness * area));
        CHECK(norm(M * ur) <= 1E-10 * std::max(1., norm(M)));

        check_drilling_body_force(element, 4, ref_force, thickness * area, label + " body force");
    }

    void add_axisymmetric_material(const shared_ptr<Domain>& D, const double rho = density) {
        auto material = std::make_shared<AxisymmetricElastic>(1, elastic_modulus, poissons_ratio, rho);
        REQUIRE(material->initialize(D) == SUANPAN_SUCCESS);
        material->set_initialized(true);
        REQUIRE(D->insert(material));
    }

    mat expand_axisymmetric_mass(const mat& scalar) {
        const auto n_node = static_cast<unsigned>(scalar.n_rows);
        mat M(2 * n_node, 2 * n_node, fill::zeros);
        for(unsigned I{0}; I < n_node; ++I)
            for(unsigned J{0}; J < n_node; ++J)
                for(unsigned K{0}; K < 2; ++K) M(2 * I + K, 2 * J + K) = scalar(I, J);
        return M;
    }

    mat axisymmetric_quad_reference_mass(const std::vector<vec>& coor, const double rho, const unsigned order = 6) {
        const auto n_node = static_cast<unsigned>(coor.size());
        mat ele_coor(n_node, 2);
        for(unsigned I{0}; I < n_node; ++I) {
            ele_coor(I, 0) = coor[I](0);
            ele_coor(I, 1) = coor[I](1);
        }

        const IntegrationPlan plan(2, order, IntegrationPlan::Type::GAUSS);
        mat scalar(n_node, n_node, fill::zeros);
        for(unsigned I{0}; I < plan.n_rows; ++I) {
            const vec t_vec{plan(I, 0), plan(I, 1)};
            const auto n = suanpan::shape::quad<Order::FUN>(t_vec, n_node);
            const auto pn = suanpan::shape::quad<Order::DER>(t_vec, n_node);
            const auto radius = (n * ele_coor.col(0)).eval()(0);
            const auto factor = rho * datum::tau * radius * det(pn * ele_coor) * plan.weight(I);
            scalar += factor * n.t() * n;
        }
        return expand_axisymmetric_mass(scalar);
    }

    mat axisymmetric_triangle_reference_mass(const std::vector<vec>& coor, const double rho, const unsigned order = 5) {
        mat ele_coor(3, 3);
        ele_coor.col(0).fill(1.);
        for(unsigned I{0}; I < 3; ++I) {
            ele_coor(I, 1) = coor[I](0);
            ele_coor(I, 2) = coor[I](1);
        }
        const mat inv_coor = inv(ele_coor);
        const auto area = .5 * std::abs(det(ele_coor));

        const IntegrationPlan plan(2, order, IntegrationPlan::Type::TRIANGLE);
        mat scalar(3, 3, fill::zeros);
        for(unsigned I{0}; I < plan.n_rows; ++I) {
            const vec point = trans(plan.coor(I) * ele_coor.cols(1, 2));
            const rowvec n = rowvec{1., point(0), point(1)} * inv_coor;
            const auto factor = rho * datum::tau * area * point(0) * plan.weight(I);
            scalar += factor * n.t() * n;
        }
        return expand_axisymmetric_mass(scalar);
    }

    void check_axisymmetric_mass(const Element& element, const mat& reference, const std::string& label) {
        INFO(label);
        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == reference.n_rows);
        REQUIRE(M.n_cols == reference.n_cols);
        check_symmetry(M);
        check_positive_semidefinite(M);
        check_close(M, reference, 1E-11, label);
        CHECK(rank(M) == M.n_rows);
        check_close(element.get_current_mass(), reference, 1E-12, label + " current");
    }

    void check_axisymmetric_total_mass(const mat& M, const unsigned n_node, const double expected, const std::string& label) {
        INFO(label);
        const auto radial = uniform_translation(n_node, 2, 0);
        const auto axial = uniform_translation(n_node, 2, 1);
        CHECK(dot(radial, M * radial) == Approx(expected).epsilon(1E-12));
        CHECK(dot(axial, M * axial) == Approx(expected).epsilon(1E-12));
    }

    void add_elastic1d_material(const shared_ptr<Domain>& D, const unsigned tag, const double rho, const double E = 1E6) {
        auto material = std::make_shared<Elastic1D>(tag, E, rho);
        REQUIRE(material->initialize(D) == SUANPAN_SUCCESS);
        material->set_initialized(true);
        REQUIRE(D->insert(material));
    }

    struct MVLEMData {
        std::vector<double> width, height, ratio;
        std::vector<double> concrete_density, steel_density;
    };

    std::vector<double> mvlem_fibre_eccentricities(const MVLEMData& data) {
        auto total_width = 0.;
        for(const auto B : data.width) total_width += B;

        std::vector<double> eccentricity(data.width.size());
        auto cursor = -.5 * total_width;
        for(unsigned I{0}; I < data.width.size(); ++I) {
            eccentricity[I] = cursor + .5 * data.width[I];
            cursor += data.width[I];
        }
        return eccentricity;
    }

    mat mvlem_transform(const std::vector<vec>& coor) {
        const auto dx = coor[1](0) - coor[0](0);
        const auto dy = coor[1](1) - coor[0](1);
        const auto length = std::hypot(dx, dy);

        mat T(6, 6, fill::zeros);
        T(0, 0) = T(3, 3) = dy / length;
        T(0, 1) = T(3, 4) = -dx / length;
        T(1, 0) = T(4, 3) = dx / length;
        T(1, 1) = T(4, 4) = dy / length;
        T(2, 2) = T(5, 5) = 1.;
        return T;
    }

    mat mvlem_reference_local_mass(const MVLEMData& data, const double length) {
        const auto eccentricity = mvlem_fibre_eccentricities(data);
        const IntegrationPlan plan(2, 4, IntegrationPlan::Type::GAUSS);

        mat local(6, 6, fill::zeros);
        for(unsigned I{0}; I < data.width.size(); ++I) {
            const auto half_width = .5 * data.width[I];
            const auto areal_density = data.height[I] * ((1. - data.ratio[I]) * data.concrete_density[I] + data.ratio[I] * data.steel_density[I]);
            for(unsigned J{0}; J < plan.n_rows; ++J) {
                const auto x = eccentricity[I] + half_width * plan(J, 0);
                const auto s = .5 * length * (1. + plan(J, 1));
                const auto weight = areal_density * half_width * .5 * length * plan.weight(J);
                const auto n1 = 1. - s / length;
                const auto n2 = s / length;

                rowvec h{6, fill::zeros};
                h(0) = n1;
                h(3) = n2;

                rowvec v{6, fill::zeros};
                v(1) = n1;
                v(2) = x * n1;
                v(4) = n2;
                v(5) = x * n2;

                local += weight * (h.t() * h + v.t() * v);
            }
        }
        return local;
    }

    mat mvlem_reference_global_mass(const std::vector<vec>& coor, const MVLEMData& data) {
        const auto length = norm(coor[1] - coor[0]);
        const auto T = mvlem_transform(coor);
        return T.t() * mvlem_reference_local_mass(data, length) * T;
    }

    double mvlem_total_mass(const MVLEMData& data, const double length) {
        auto mass = 0.;
        for(unsigned I{0}; I < data.width.size(); ++I) mass += data.width[I] * data.height[I] * ((1. - data.ratio[I]) * data.concrete_density[I] + data.ratio[I] * data.steel_density[I]) * length;
        return mass;
    }

    double mvlem_reference_rotational_inertia(const std::vector<vec>& coor, const MVLEMData& data, const vec& origin) {
        const vec chord = coor[1] - coor[0];
        const auto length = norm(chord);
        const vec axial = chord / length;
        const vec transverse{axial(1), -axial(0)};
        const auto eccentricity = mvlem_fibre_eccentricities(data);
        const IntegrationPlan plan(2, 4, IntegrationPlan::Type::GAUSS);

        auto inertia = 0.;
        for(unsigned I{0}; I < data.width.size(); ++I) {
            const auto half_width = .5 * data.width[I];
            const auto areal_density = data.height[I] * ((1. - data.ratio[I]) * data.concrete_density[I] + data.ratio[I] * data.steel_density[I]);
            for(unsigned J{0}; J < plan.n_rows; ++J) {
                const auto x = eccentricity[I] + half_width * plan(J, 0);
                const auto s = .5 * length * (1. + plan(J, 1));
                const auto weight = areal_density * half_width * .5 * length * plan.weight(J);
                const vec point = coor[0] + s * axial + x * transverse;
                const vec offset = point - origin;
                inertia += weight * dot(offset, offset);
            }
        }
        return inertia;
    }

    vec mvlem_rigid_rotation_field(const std::vector<vec>& coor, const vec& origin) {
        vec field(6, fill::zeros);
        for(unsigned I{0}; I < 2; ++I) {
            const vec offset = coor[I] - origin;
            field(3 * I) = -offset(1);
            field(3 * I + 1) = offset(0);
            field(3 * I + 2) = 1.;
        }
        return field;
    }

    vec mvlem_translation_field(const unsigned direction) {
        vec field(6, fill::zeros);
        field(direction) = 1.;
        field(3 + direction) = 1.;
        return field;
    }
} // namespace

TEST_CASE("Reduced stiffness preserves consistent mass and body force", "[Element][Element.Mass]") {
    const auto distorted = GENERATE(false, true);
    const auto check = [distorted](Element& reduced, Element& full, mat coor) {
        const auto dim = coor.n_cols;
        const auto count = coor.n_rows;
        CAPTURE(distorted);
        if(distorted)
            for(uword J{0}; J < dim; ++J)
                for(uword I{0}; I < count; ++I) coor(I, J) += .15 * std::sin(static_cast<double>(3 * I + 5 * J + 1));

        const auto D = make_domain();
        if(dim == 2) add_material(D);
        else add_material3d(D);
        for(uword I{0}; I < count; ++I) REQUIRE(D->insert(std::make_shared<Node>(I + 1, vec(coor.row(I).t()))));
        prepare(full, D);
        prepare(reduced, D);

        mat reference(count, count, fill::zeros);
        vec load(count, fill::zeros);
        const IntegrationPlan plan(dim, 6, IntegrationPlan::Type::GAUSS);
        for(unsigned I{0}; I < plan.n_rows; ++I) {
            const vec point = plan.coor(I).t();
            const auto n = dim == 2 ? suanpan::shape::quad<Order::FUN>(point, count) : suanpan::shape::cube<Order::FUN>(point, count);
            const auto pn = dim == 2 ? suanpan::shape::quad<Order::DER>(point, count) : suanpan::shape::cube<Order::DER>(point, count);
            const auto weight = plan.weight(I) * det(pn * coor) * (dim == 2 ? thickness : 1.);
            reference += density * weight * n.t() * n;
            load += weight * n.t();
        }
        const auto& mass = reduced.get_initial_mass();
        check_close(mass, full.get_initial_mass(), 1E-12, "same mass for both schemes");
        CHECK(mass.is_sympd());
        const mat expected = kron(reference, eye(dim, dim));
        CHECK(norm(mass - expected, "fro") <= (distorted ? .003 : 1E-12) * norm(expected, "fro"));
        for(unsigned J{0}; J < dim; ++J) {
            const auto force = form_body_force(reduced, J);
            check_close(force, form_body_force(full, J), 1E-12, "same load for both schemes");
            const auto index = dof_index(count, dim, J);
            CHECK(norm(force(index) - load) <= (distorted ? .0001 : 1E-12) * norm(load));
            check_close(sum(mass.cols(index), 1), density * force, 1E-12, "uniform acceleration");
        }
    };

    SECTION("CP4") {
        CP4 reduced(1, regspace<uvec>(1, 4), 1, thickness, .1, true, false), full(2, regspace<uvec>(1, 4), 1, thickness, .1, false, false);
        check(reduced, full, suanpan::geometry::quad_node(4));
    }
    SECTION("CP8") {
        CP8 reduced(1, regspace<uvec>(1, 8), 1, thickness, true), full(2, regspace<uvec>(1, 8), 1, thickness);
        check(reduced, full, suanpan::geometry::quad_node(8));
    }
    SECTION("C3D8") {
        for(const auto scheme : {'R', 'I'}) {
            CAPTURE(scheme);
            C3D8 reduced(1, regspace<uvec>(1, 8), 1, .1, scheme, false), full(2, regspace<uvec>(1, 8), 1, .1, 'F', false);
            check(reduced, full, suanpan::geometry::hex_node(8));
        }
    }
    SECTION("C3D20") {
        C3D20 reduced(1, regspace<uvec>(1, 20), 1, true), full(2, regspace<uvec>(1, 20), 1);
        check(reduced, full, suanpan::geometry::hex_node(20));
    }
}

TEST_CASE("CP6 body force with nonuniform edge nodes", "[Element][Element.Mass]") {
    const std::vector<vec> coor{{0., 0.}, {2., 0.}, {0., 1.}, {.8, 0.}, {1., .5}, {0., .5}};
    const auto [mass, load] = triangle6_reference(coor, density, thickness);
    for(const auto rho : {0., density}) {
        const auto D = make_domain();
        add_material(D, rho);
        add_nodes(D, coor);
        CP6 element(1, regspace<uvec>(1, 6), 1, thickness);
        prepare(element, D);
        if(rho > 0.) check_close(element.get_initial_mass(), kron(mass, eye(2, 2)), 1E-12, "CP6 mass");
        else CHECK(element.get_initial_mass().is_empty());
        check_close(form_body_force(element, 0), kron(load, vec{1., 0.}), 1E-12, "CP6 load");
    }
}

TEST_CASE("Plate consistent mass and body force", "[Element][Element.Plate]") {
    SECTION("DKT3") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{0., 1., 0.}});

        DKT3 element(1, uvec{1, 2, 3}, 1, thickness);
        prepare(element, D);
        check_plate_dof(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 9);

        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto area = .5;
        const auto mass = density * thickness;
        const auto rotary = mass * thickness * thickness / 12.;

        check_close(M(dof_index(3, 3, 0), dof_index(3, 3, 0)), triangle_mass(mass, area), 1E-12, "translation");
        check_close(M(dof_index(3, 3, 1), dof_index(3, 3, 1)), triangle_mass(rotary, area), 1E-12, "rotation x");
        check_close(M(dof_index(3, 3, 2), dof_index(3, 3, 2)), triangle_mass(rotary, area), 1E-12, "rotation y");

        const auto load = form_body_force(element, 0);
        REQUIRE(load.n_elem == 9);
        check_zero(load(dof_index(3, 3, 1)).max());
        check_zero(load(dof_index(3, 3, 2)).max());
        for(unsigned I{0}; I < 3; ++I) CHECK(load(I * 3) == Approx(thickness * area / 3.));
    }

    SECTION("DKT3 distorted") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{2., 0., 0.}, vec{.5, 1., 0.}});

        DKT3 element(1, uvec{1, 2, 3}, 1, thickness);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 9);

        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto area = 1.;
        const auto mass = density * thickness;
        const auto rotary = mass * thickness * thickness / 12.;

        check_close(M(dof_index(3, 3, 0), dof_index(3, 3, 0)), triangle_mass(mass, area), 1E-12, "translation");
        check_close(M(dof_index(3, 3, 1), dof_index(3, 3, 1)), triangle_mass(rotary, area), 1E-12, "rotation x");
        check_close(M(dof_index(3, 3, 2), dof_index(3, 3, 2)), triangle_mass(rotary, area), 1E-12, "rotation y");

        const auto load = form_body_force(element, 0);
        REQUIRE(load.n_elem == 9);
        check_zero(load(dof_index(3, 3, 1)).max());
        check_zero(load(dof_index(3, 3, 2)).max());
        for(unsigned I{0}; I < 3; ++I) CHECK(load(I * 3) == Approx(thickness * area / 3.));
    }

    SECTION("DKT4") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}});

        DKT4 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);
        check_plate_dof(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 12);

        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto area = 1.;
        const auto mass = density * thickness;
        const auto rotary = mass * thickness * thickness / 12.;

        check_close(M(dof_index(4, 3, 0), dof_index(4, 3, 0)), quad_mass(mass, area), 1E-12, "translation");
        check_close(M(dof_index(4, 3, 1), dof_index(4, 3, 1)), quad_mass(rotary, area), 1E-12, "rotation x");
        check_close(M(dof_index(4, 3, 2), dof_index(4, 3, 2)), quad_mass(rotary, area), 1E-12, "rotation y");

        const auto load = form_body_force(element, 0);
        REQUIRE(load.n_elem == 12);
        check_zero(load(dof_index(4, 3, 1)).max());
        check_zero(load(dof_index(4, 3, 2)).max());
        for(unsigned I{0}; I < 4; ++I) CHECK(load(I * 3) == Approx(thickness * area / 4.));
    }

    SECTION("DKT4 trapezoid") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{2., 0., 0.}, vec{1.5, 1., 0.}, vec{.5, 1., 0.}});

        DKT4 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 12);

        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto trapezoid_area = 1.5;
        const auto mass = density * thickness;

        CHECK(accu(M(dof_index(4, 3, 0), dof_index(4, 3, 0))) == Approx(mass * trapezoid_area));

        const auto load = form_body_force(element, 0);
        REQUIRE(load.n_elem == 12);
        check_zero(load(dof_index(4, 3, 1)).max());
        check_zero(load(dof_index(4, 3, 2)).max());
        CHECK(accu(load(dof_index(4, 3, 0))) == Approx(thickness * trapezoid_area));
    }

    SECTION("Mindlin") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}});

        Mindlin element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);
        check_plate_dof(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 12);

        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto area = 1.;
        const auto mass = density * thickness;
        const auto rotary = mass * thickness * thickness / 12.;

        check_close(M(dof_index(4, 3, 0), dof_index(4, 3, 0)), quad_mass(mass, area), 1E-12, "translation");
        check_close(M(dof_index(4, 3, 1), dof_index(4, 3, 1)), quad_mass(rotary, area), 1E-12, "rotation x");
        check_close(M(dof_index(4, 3, 2), dof_index(4, 3, 2)), quad_mass(rotary, area), 1E-12, "rotation y");

        const auto load = form_body_force(element, 0);
        REQUIRE(load.n_elem == 12);
        check_zero(load(dof_index(4, 3, 1)).max());
        check_zero(load(dof_index(4, 3, 2)).max());
        for(unsigned I{0}; I < 4; ++I) CHECK(load(I * 3) == Approx(thickness * area / 4.));
    }

    SECTION("Mindlin sheared") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{2., 0., 0.}, vec{2.5, 1., 0.}, vec{.5, 1., 0.}});

        Mindlin element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 12);

        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto area = 2.;
        const auto mass = density * thickness;
        const auto rotary = mass * thickness * thickness / 12.;

        check_close(M(dof_index(4, 3, 0), dof_index(4, 3, 0)), quad_mass(mass, area), 1E-12, "translation");
        check_close(M(dof_index(4, 3, 1), dof_index(4, 3, 1)), quad_mass(rotary, area), 1E-12, "rotation x");
        check_close(M(dof_index(4, 3, 2), dof_index(4, 3, 2)), quad_mass(rotary, area), 1E-12, "rotation y");

        const auto load = form_body_force(element, 0);
        REQUIRE(load.n_elem == 12);
        check_zero(load(dof_index(4, 3, 1)).max());
        check_zero(load(dof_index(4, 3, 2)).max());
        for(unsigned I{0}; I < 4; ++I) CHECK(load(I * 3) == Approx(thickness * area / 4.));
    }
}

TEST_CASE("Shell consistent mass and body force", "[Element][Element.Shell]") {
    const auto area = 1.;
    const auto mass = density * thickness;
    const auto rotary = mass * thickness * thickness / 12.;

    const std::vector<vec> flat_quad{vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}};
    const auto theta = .6;
    const std::vector<vec> inclined_quad{vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., std::cos(theta), std::sin(theta)}, vec{0., std::cos(theta), std::sin(theta)}};

    SECTION("DKTS3") {
        auto D = make_domain();
        add_material(D);
        const std::vector<vec> coor{vec{0., 0., 0.}, vec{1., 0., 0.}, vec{0., 1., 0.}};
        add_nodes(D, coor);

        DKTS3 element(1, uvec{1, 2, 3}, 1, thickness);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 18);

        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto triangle_area = .5;
        for(unsigned K{0}; K < 3; ++K) check_close(M(dof_index(3, 6, K), dof_index(3, 6, K)), triangle_mass(mass, triangle_area), 1E-12, "translation");
        check_close(M(dof_index(3, 6, 3), dof_index(3, 6, 3)), triangle_mass(rotary, triangle_area), 1E-12, "rotation x");
        check_close(M(dof_index(3, 6, 4), dof_index(3, 6, 4)), triangle_mass(rotary, triangle_area), 1E-12, "rotation y");

        const mat drilling = M(dof_index(3, 6, 5), dof_index(3, 6, 5));
        CHECK(drilling.diag().min() > 1E-4);
        check_zero(accu(drilling));
        CHECK(norm(M(dof_index(3, 6, 0), dof_index(3, 6, 5))) > 1E-4);
        CHECK(norm(M(dof_index(3, 6, 1), dof_index(3, 6, 5))) > 1E-4);

        const auto rotation = rigid_rotation(coor, vec{0., 0., 1.}, vec{0., 0., 0.});
        CHECK(dot(rotation, M * rotation) == Approx(mass * triangle_area / 3.));

        for(unsigned K{0}; K < 3; ++K) {
            const auto load = form_body_force(element, K);
            REQUIRE(load.n_elem == 18);
            for(unsigned I{0}; I < 3; ++I) CHECK(load(I * 6 + K) == Approx(thickness * triangle_area / 3.));
            check_planar_body_force(load, 3, K);
        }
    }

    SECTION("S4") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, flat_quad);

        S4 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 24);

        check_symmetry(M);
        check_positive_semidefinite(M);

        for(unsigned K{0}; K < 3; ++K) check_close(M(dof_index(4, 6, K), dof_index(4, 6, K)), quad_mass(mass, area), 1E-12, "translation");
        check_close(M(dof_index(4, 6, 3), dof_index(4, 6, 3)), quad_mass(rotary, area), 1E-12, "rotation x");
        check_close(M(dof_index(4, 6, 4), dof_index(4, 6, 4)), quad_mass(rotary, area), 1E-12, "rotation y");
        check_close(M(dof_index(4, 6, 5), dof_index(4, 6, 5)), flat_quad_drilling_mass(), 1E-12, "drilling");
        CHECK(norm(M(dof_index(4, 6, 0), dof_index(4, 6, 5))) > 1E-4);
        CHECK(norm(M(dof_index(4, 6, 1), dof_index(4, 6, 5))) > 1E-4);

        const auto rotation = rigid_rotation(flat_quad, vec{0., 0., 1.}, vec{0., 0., 0.});
        CHECK(dot(rotation, M * rotation) == Approx(mass * area * 2. / 3.));

        for(unsigned K{0}; K < 3; ++K) {
            const auto load = form_body_force(element, K);
            REQUIRE(load.n_elem == 24);
            for(unsigned I{0}; I < 4; ++I) CHECK(load(I * 6 + K) == Approx(thickness * area / 4.));
            check_planar_body_force(load, 4, K);
        }
    }

    SECTION("S4 sheared") {
        auto D = make_domain();
        add_material(D);
        const std::vector<vec> coor{vec{0., 0., 0.}, vec{2., 0., 0.}, vec{2.5, 1., 0.}, vec{.5, 1., 0.}};
        add_nodes(D, coor);

        S4 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 24);

        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto sheared_area = 2.;
        for(unsigned K{0}; K < 3; ++K) check_close(M(dof_index(4, 6, K), dof_index(4, 6, K)), quad_mass(mass, sheared_area), 1E-12, "translation");
        check_close(M(dof_index(4, 6, 3), dof_index(4, 6, 3)), quad_mass(rotary, sheared_area), 1E-12, "rotation x");
        check_close(M(dof_index(4, 6, 4), dof_index(4, 6, 4)), quad_mass(rotary, sheared_area), 1E-12, "rotation y");

        const mat drilling = M(dof_index(4, 6, 5), dof_index(4, 6, 5));
        CHECK(drilling.diag().min() > 1E-4);
        check_zero(accu(drilling));

        const auto rotation = rigid_rotation(coor, vec{0., 0., 1.}, vec{0., 0., 0.});
        CHECK(dot(rotation, M * rotation) == Approx(mass * 4.5));

        for(unsigned K{0}; K < 3; ++K) {
            const auto load = form_body_force(element, K);
            REQUIRE(load.n_elem == 24);
            for(unsigned I{0}; I < 4; ++I) CHECK(load(I * 6 + K) == Approx(thickness * sheared_area / 4.));
            check_planar_body_force(load, 4, K);
        }
    }

    SECTION("S4 trapezoid") {
        auto D = make_domain();
        add_material(D);
        const std::vector<vec> coor{vec{0., 0., 0.}, vec{2., 0., 0.}, vec{1.5, 1., 0.}, vec{.5, 1., 0.}};
        add_nodes(D, coor);

        S4 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 24);

        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto trapezoid_area = 1.5;
        for(unsigned K{0}; K < 3; ++K) CHECK(accu(M(dof_index(4, 6, K), dof_index(4, 6, K))) == Approx(mass * trapezoid_area));

        const mat drilling = M(dof_index(4, 6, 5), dof_index(4, 6, 5));
        CHECK(drilling.diag().min() > 1E-4);
        check_zero(accu(drilling));

        const auto rotation = rigid_rotation(coor, vec{0., 0., 1.}, vec{0., 0., 0.});
        CHECK(dot(rotation, M * rotation) == Approx(mass * 107. / 48.));

        for(unsigned K{0}; K < 3; ++K) {
            const auto load = form_body_force(element, K);
            REQUIRE(load.n_elem == 24);
            CHECK(accu(load(dof_index(4, 6, K))) == Approx(thickness * trapezoid_area));
            check_planar_body_force(load, 4, K);
        }
    }

    SECTION("SGCMS") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, flat_quad);

        SGCMS element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 24);

        check_symmetry(M);
        check_positive_semidefinite(M);

        for(unsigned K{0}; K < 3; ++K) check_close(M(dof_index(4, 6, K), dof_index(4, 6, K)), quad_mass(mass, area), 1E-12, "translation");
        check_close(M(dof_index(4, 6, 3), dof_index(4, 6, 3)), quad_mass(rotary, area), 1E-12, "rotation x");
        check_close(M(dof_index(4, 6, 4), dof_index(4, 6, 4)), quad_mass(rotary, area), 1E-12, "rotation y");
        check_close(M(dof_index(4, 6, 5), dof_index(4, 6, 5)), flat_quad_drilling_mass(), 1E-12, "drilling");
        CHECK(norm(M(dof_index(4, 6, 0), dof_index(4, 6, 5))) > 1E-4);
        CHECK(norm(M(dof_index(4, 6, 1), dof_index(4, 6, 5))) > 1E-4);

        const auto rotation = rigid_rotation(flat_quad, vec{0., 0., 1.}, vec{0., 0., 0.});
        CHECK(dot(rotation, M * rotation) == Approx(mass * area * 2. / 3.));

        for(unsigned K{0}; K < 3; ++K) {
            const auto load = form_body_force(element, K);
            REQUIRE(load.n_elem == 24);
            for(unsigned I{0}; I < 4; ++I) CHECK(load(I * 6 + K) == Approx(thickness * area / 4.));
            check_planar_body_force(load, 4, K);
        }
    }

    SECTION("SGCMS inclined") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, inclined_quad);

        SGCMS element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        const auto R = local_frame(inclined_quad);
        const vec origin{0., 0., 0.};

        check_symmetry(M);
        check_positive_semidefinite(M);

        for(unsigned K{0}; K < 3; ++K) {
            const auto field = uniform_translation(4, 6, K);
            CHECK(dot(field, M * field) == Approx(mass * area));
        }

        const auto spin = rigid_rotation(inclined_quad, R.col(2), origin);
        CHECK(dot(spin, M * spin) == Approx(mass * area * 2. / 3.));
        for(unsigned L{0}; L < 2; ++L) {
            const auto tilt = rigid_rotation(inclined_quad, R.col(L), origin);
            CHECK(dot(tilt, M * tilt) == Approx(mass * area / 3. + rotary * area));
        }

        for(unsigned K{0}; K < 3; ++K) {
            const auto load = form_body_force(element, K);
            for(unsigned L{0}; L < 3; ++L)
                for(unsigned I{0}; I < 4; ++I)
                    if(L == K) CHECK(load(I * 6 + L) == Approx(thickness * area / 4.));
                    else check_zero(load(I * 6 + L));
            CHECK(rotational_body_force_norm(load, 4) > 1E-4);
            check_zero(norm(rotational_body_force_sum(load, 4)));
        }
    }

    SECTION("S4 inclined") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, inclined_quad);

        S4 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        const auto R = local_frame(inclined_quad);
        const vec origin{0., 0., 0.};

        check_symmetry(M);
        check_positive_semidefinite(M);

        for(unsigned K{0}; K < 3; ++K) {
            const auto field = uniform_translation(4, 6, K);
            CHECK(dot(field, M * field) == Approx(mass * area));
            for(unsigned L{0}; L < 3; ++L) check_zero(dot(field, M * uniform_rotation(4, 6, R.col(L))));
        }

        const auto spin = rigid_rotation(inclined_quad, R.col(2), origin);
        CHECK(dot(spin, M * spin) == Approx(mass * area * 2. / 3.));
        for(unsigned L{0}; L < 2; ++L) {
            const auto tilt = rigid_rotation(inclined_quad, R.col(L), origin);
            CHECK(dot(tilt, M * tilt) == Approx(mass * area / 3. + rotary * area));
        }

        for(unsigned K{0}; K < 3; ++K) {
            const auto load = form_body_force(element, K);
            for(unsigned L{0}; L < 3; ++L)
                for(unsigned I{0}; I < 4; ++I)
                    if(L == K) CHECK(load(I * 6 + L) == Approx(thickness * area / 4.));
                    else check_zero(load(I * 6 + L));
            CHECK(rotational_body_force_norm(load, 4) > 1E-4);
            check_zero(norm(rotational_body_force_sum(load, 4)));
        }
    }
}

TEST_CASE("Plate and shell zero density", "[Element][Element.Mass]") {
    SECTION("Plate") {
        auto D = make_domain();
        add_material(D, 0.);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{0., 1., 0.}});

        DKT3 element(1, uvec{1, 2, 3}, 1, thickness);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
    }

    SECTION("Shell") {
        auto D = make_domain();
        add_material(D, 0.);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}});

        S4 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
    }
}

TEST_CASE("Nonlocal element consistent mass and body force", "[Element][Element.Nonlocal]") {
    SECTION("NonlocalCP4") {
        auto D = make_domain();
        add_nonlocal_material2d(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}});

        NonlocalCP4 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 12);
        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto mass_per_area = density * thickness;
        for(unsigned K{0}; K < 2; ++K) check_close(M(dof_index(4, 3, K), dof_index(4, 3, K)), quad_mass(mass_per_area, 1.), 1E-12, "translation");
        for(unsigned I{0}; I < 4; ++I) {
            check_zero(norm(M.row(I * 3 + 2u)));
            check_zero(norm(M.col(I * 3 + 2u)));
        }

        for(unsigned K{0}; K < 2; ++K) {
            const auto load = form_body_force(element, K);
            REQUIRE(load.n_elem == 12);
            for(unsigned I{0}; I < 4; ++I) {
                for(unsigned L{0}; L < 2; ++L)
                    if(L == K) CHECK(load(I * 3 + L) == Approx(thickness / 4.));
                    else check_zero(load(I * 3 + L));
                check_zero(load(I * 3 + 2u));
            }
        }
        check_zero(norm(form_body_force(element, 2)));
    }

    SECTION("NonlocalC3D8") {
        auto D = make_domain();
        add_nonlocal_material3d(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}, vec{0., 0., 1.}, vec{1., 0., 1.}, vec{1., 1., 1.}, vec{0., 1., 1.}});

        NonlocalC3D8 element(1, uvec{1, 2, 3, 4, 5, 6, 7, 8}, 1);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 32);
        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto expected = unit_cube_mass(density);
        for(unsigned K{0}; K < 3; ++K) check_close(M(dof_index(8, 4, K), dof_index(8, 4, K)), expected, 1E-12, "translation");
        for(unsigned I{0}; I < 8; ++I) {
            check_zero(norm(M.row(I * 4 + 3u)));
            check_zero(norm(M.col(I * 4 + 3u)));
        }

        for(unsigned K{0}; K < 3; ++K) {
            const auto load = form_body_force(element, K);
            REQUIRE(load.n_elem == 32);
            for(unsigned I{0}; I < 8; ++I) {
                for(unsigned L{0}; L < 3; ++L)
                    if(L == K) CHECK(load(I * 4 + L) == Approx(1. / 8.));
                    else check_zero(load(I * 4 + L));
                check_zero(load(I * 4 + 3u));
            }
        }
        check_zero(norm(form_body_force(element, 3)));
    }
}

TEST_CASE("Damage element consistent mass and body force", "[Element][Element.Damage]") {
    SECTION("DCP3") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{0., 1., 0.}});

        DCP3 element(1, uvec{1, 2, 3}, 1, 1., 1., thickness, false);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 9);
        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto mass_per_area = density * thickness;
        for(unsigned K{0}; K < 2; ++K) check_close(M(dof_index(3, 3, K), dof_index(3, 3, K)), triangle_mass(mass_per_area, .5), 1E-12, "translation");
        for(unsigned I{0}; I < 3; ++I) {
            check_zero(norm(M.row(I * 3 + 2u)));
            check_zero(norm(M.col(I * 3 + 2u)));
        }

        for(unsigned K{0}; K < 2; ++K) {
            const auto load = form_body_force(element, K);
            REQUIRE(load.n_elem == 9);
            for(unsigned I{0}; I < 3; ++I) {
                for(unsigned L{0}; L < 2; ++L)
                    if(L == K) CHECK(load(I * 3 + L) == Approx(thickness / 6.));
                    else check_zero(load(I * 3 + L));
                check_zero(load(I * 3 + 2u));
            }
        }
        check_zero(norm(form_body_force(element, 2)));
    }

    SECTION("DCP4") {
        auto D = make_domain();
        add_material(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}});

        DCP4 element(1, uvec{1, 2, 3, 4}, 1, 1., 1., thickness, false);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 12);
        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto mass_per_area = density * thickness;
        for(unsigned K{0}; K < 2; ++K) check_close(M(dof_index(4, 3, K), dof_index(4, 3, K)), quad_mass(mass_per_area, 1.), 1E-12, "translation");
        for(unsigned I{0}; I < 4; ++I) {
            check_zero(norm(M.row(I * 3 + 2u)));
            check_zero(norm(M.col(I * 3 + 2u)));
        }

        for(unsigned K{0}; K < 2; ++K) {
            const auto load = form_body_force(element, K);
            REQUIRE(load.n_elem == 12);
            for(unsigned I{0}; I < 4; ++I) {
                for(unsigned L{0}; L < 2; ++L)
                    if(L == K) CHECK(load(I * 3 + L) == Approx(thickness / 4.));
                    else check_zero(load(I * 3 + L));
                check_zero(load(I * 3 + 2u));
            }
        }
        check_zero(norm(form_body_force(element, 2)));
    }

    SECTION("DC3D4") {
        auto D = make_domain();
        add_material3d(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{0., 1., 0.}, vec{0., 0., 1.}});

        DC3D4 element(1, uvec{1, 2, 3, 4}, 1, 1., 1., false);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 16);
        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto volume = 1. / 6.;
        for(unsigned K{0}; K < 3; ++K) check_close(M(dof_index(4, 4, K), dof_index(4, 4, K)), tetra_mass(density, volume), 1E-12, "translation");
        for(unsigned I{0}; I < 4; ++I) {
            check_zero(norm(M.row(I * 4 + 3u)));
            check_zero(norm(M.col(I * 4 + 3u)));
        }

        for(unsigned K{0}; K < 3; ++K) {
            const auto load = form_body_force(element, K);
            REQUIRE(load.n_elem == 16);
            for(unsigned I{0}; I < 4; ++I) {
                for(unsigned L{0}; L < 3; ++L)
                    if(L == K) CHECK(load(I * 4 + L) == Approx(volume / 4.));
                    else check_zero(load(I * 4 + L));
                check_zero(load(I * 4 + 3u));
            }
        }
        check_zero(norm(form_body_force(element, 3)));
    }

    SECTION("DC3D8") {
        auto D = make_domain();
        add_material3d(D);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}, vec{0., 0., 1.}, vec{1., 0., 1.}, vec{1., 1., 1.}, vec{0., 1., 1.}});

        DC3D8 element(1, uvec{1, 2, 3, 4, 5, 6, 7, 8}, 1, 1., 1., false);
        prepare(element, D);

        const auto& M = element.get_initial_mass();
        REQUIRE(M.n_rows == 32);
        check_symmetry(M);
        check_positive_semidefinite(M);

        const auto expected = unit_cube_mass(density);
        for(unsigned K{0}; K < 3; ++K) check_close(M(dof_index(8, 4, K), dof_index(8, 4, K)), expected, 1E-12, "translation");
        for(unsigned I{0}; I < 8; ++I) {
            check_zero(norm(M.row(I * 4 + 3u)));
            check_zero(norm(M.col(I * 4 + 3u)));
        }

        for(unsigned K{0}; K < 3; ++K) {
            const auto load = form_body_force(element, K);
            REQUIRE(load.n_elem == 32);
            for(unsigned I{0}; I < 8; ++I) {
                for(unsigned L{0}; L < 3; ++L)
                    if(L == K) CHECK(load(I * 4 + L) == Approx(1. / 8.));
                    else check_zero(load(I * 4 + L));
                check_zero(load(I * 4 + 3u));
            }
        }
        check_zero(norm(form_body_force(element, 3)));
    }
}

TEST_CASE("Nonlocal and damage zero density", "[Element][Element.Mass]") {
    SECTION("NonlocalCP4") {
        auto D = make_domain();
        add_nonlocal_material2d(D, 0.);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}});

        NonlocalCP4 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
        CHECK(accu(form_body_force(element, 0)) == Approx(thickness));
    }

    SECTION("NonlocalC3D8") {
        auto D = make_domain();
        add_nonlocal_material3d(D, 0.);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}, vec{0., 0., 1.}, vec{1., 0., 1.}, vec{1., 1., 1.}, vec{0., 1., 1.}});

        NonlocalC3D8 element(1, uvec{1, 2, 3, 4, 5, 6, 7, 8}, 1);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
        CHECK(accu(form_body_force(element, 0)) == Approx(1.));
    }

    SECTION("DCP3") {
        auto D = make_domain();
        add_material(D, 0.);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{0., 1., 0.}});

        DCP3 element(1, uvec{1, 2, 3}, 1, 1., 1., thickness, false);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
        CHECK(accu(form_body_force(element, 0)) == Approx(thickness * .5));
    }

    SECTION("DCP4") {
        auto D = make_domain();
        add_material(D, 0.);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}});

        DCP4 element(1, uvec{1, 2, 3, 4}, 1, 1., 1., thickness, false);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
        CHECK(accu(form_body_force(element, 0)) == Approx(thickness));
    }

    SECTION("DC3D4") {
        auto D = make_domain();
        add_material3d(D, 0.);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{0., 1., 0.}, vec{0., 0., 1.}});

        DC3D4 element(1, uvec{1, 2, 3, 4}, 1, 1., 1., false);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
        CHECK(accu(form_body_force(element, 0)) == Approx(1. / 6.));
    }

    SECTION("DC3D8") {
        auto D = make_domain();
        add_material3d(D, 0.);
        add_nodes(D, {vec{0., 0., 0.}, vec{1., 0., 0.}, vec{1., 1., 0.}, vec{0., 1., 0.}, vec{0., 0., 1.}, vec{1., 0., 1.}, vec{1., 1., 1.}, vec{0., 1., 1.}});

        DC3D8 element(1, uvec{1, 2, 3, 4, 5, 6, 7, 8}, 1, 1., 1., false);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
        CHECK(accu(form_body_force(element, 0)) == Approx(1.));
    }
}

TEST_CASE("GQ12 mass and body force", "[Element][Element.Membrane]") {
    const auto run = [](const bool distorted) {
        const auto coor = quad_nodes(4, distorted);
        const auto area = distorted ? 1.5 : 1.;
        auto D = make_domain();
        add_material(D);
        add_nodes(D, coor);

        GQ12 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        check_drilling_quad_mass_and_force(element, D, coor, area, distorted ? "GQ12 distorted" : "GQ12");
    };

    SECTION("Square") { run(false); }
    SECTION("Distorted") { run(true); }
}

TEST_CASE("CSM mass and body force", "[Element][Element.Membrane]") {
    SECTION("CSMQ4") {
        const auto coor = quad_nodes(4, true);
        auto D = make_domain();
        add_material(D);
        add_nodes(D, coor);

        CSMQ4 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        check_quad_membrane_mass_and_force(element, D, coor, 4, 1.5, "CSMQ4");
    }

    SECTION("CSMQ5") {
        const auto coor = quad_nodes(5, true);
        auto D = make_domain();
        add_material(D);
        add_nodes(D, coor);

        CSMQ5 element(1, uvec{1, 2, 3, 4, 5}, 1, thickness);
        check_quad_membrane_mass_and_force(element, D, coor, 5, 1.5, "CSMQ5");
    }

    SECTION("CSMQ6") {
        const auto coor = quad_nodes(6, true);
        auto D = make_domain();
        add_material(D);
        add_nodes(D, coor);

        CSMQ6 element(1, uvec{1, 2, 3, 4, 5, 6}, 1, thickness);
        check_quad_membrane_mass_and_force(element, D, coor, 6, 1.5, "CSMQ6");
    }

    SECTION("CSMQ7") {
        const auto coor = quad_nodes(7, true);
        auto D = make_domain();
        add_material(D);
        add_nodes(D, coor);

        CSMQ7 element(1, uvec{1, 2, 3, 4, 5, 6, 7}, 1, thickness);
        check_quad_membrane_mass_and_force(element, D, coor, 7, 1.5, "CSMQ7");
    }

    SECTION("CSMQ8") {
        const auto coor = quad_nodes(8, true);
        auto D = make_domain();
        add_material(D);
        add_nodes(D, coor);

        CSMQ8 element(1, uvec{1, 2, 3, 4, 5, 6, 7, 8}, 1, thickness);
        check_quad_membrane_mass_and_force(element, D, coor, 8, 1.5, "CSMQ8");
    }

    SECTION("CSMT3") {
        const std::vector<vec> coor{vec{0., 0., 0.}, vec{2., 0., 0.}, vec{1., 1., 0.}};
        const auto area = 1.;
        auto D = make_domain();
        add_material(D);
        add_nodes(D, coor);

        CSMT3 element(1, uvec{1, 2, 3}, 1, thickness);
        prepare(element, D);

        const auto ref_mass = triangle_mass(density * thickness, area);
        vec ref_force(3);
        ref_force.fill(thickness * area / 3.);

        check_translation_mass(element.get_initial_mass(), 3, ref_mass, density * thickness * area, "CSMT3 mass");
        check_translation_body_force(element, 3, ref_force, thickness * area, "CSMT3 body force");
    }

    SECTION("CSMT6") {
        const std::vector<vec> corners{vec{0., 0., 0.}, vec{2., 0., 0.}, vec{1., 1., 0.}};
        std::vector<vec> coor = corners;
        for(unsigned I{0}; I < 3; ++I) coor.emplace_back(.5 * (corners[I] + corners[(I + 1) % 3]));
        const auto area = 1.;
        auto D = make_domain();
        add_material(D);
        add_nodes(D, coor);

        CSMT6 element(1, uvec{1, 2, 3, 4, 5, 6}, 1, thickness);
        prepare(element, D);

        const auto [ref_mass, ref_force] = triangle6_reference(coor, density, thickness);

        check_translation_mass(element.get_initial_mass(), 6, ref_mass, density * thickness * area, "CSMT6 mass");
        check_translation_body_force(element, 6, ref_force, thickness * area, "CSMT6 body force");

        for(unsigned I{0}; I < 3; ++I) check_zero(ref_force(I));
        for(unsigned I{3}; I < 6; ++I) CHECK(ref_force(I) == Approx(thickness * area / 3.));
    }
}

TEST_CASE("SGCMQ and GCMQ mass and body force", "[Element][Element.Membrane]") {
    const auto coor = quad_nodes(4, true);

    const auto D = make_domain();
    add_material(D);
    add_nodes(D, coor);
    SGCMQ reference(1, uvec{1, 2, 3, 4}, 1, thickness, -1., 'G');
    check_drilling_quad_mass_and_force(reference, D, coor, 1.5, "SGCMQG");

    const auto scheme = GENERATE('I', 'G', 'L');
    CAPTURE(scheme);
    const auto check = [&](Element& element) {
        prepare(element, D);
        check_close(element.get_initial_mass(), reference.get_initial_mass(), 1E-12, "scheme independent mass");
        for(unsigned K{0}; K < 3; ++K) check_close_vec(form_body_force(element, K), form_body_force(reference, K), 1E-12, "scheme independent load");
    };
    SGCMQ simplified(2, uvec{1, 2, 3, 4}, 1, thickness, -1., scheme);
    GCMQ enhanced(3, uvec{1, 2, 3, 4}, 1, thickness, -1., scheme);
    check(simplified);
    check(enhanced);
}

TEST_CASE("Membrane zero density", "[Element][Element.Mass]") {
    SECTION("GQ12") {
        const auto coor = quad_nodes(4);
        auto D = make_domain();
        add_material(D, 0.);
        add_nodes(D, coor);

        GQ12 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
        CHECK(accu(form_body_force(element, 0)(dof_index(4, 3, 0))) == Approx(thickness));
    }

    SECTION("CSMQ4") {
        const auto coor = quad_nodes(4);
        auto D = make_domain();
        add_material(D, 0.);
        add_nodes(D, coor);

        CSMQ4 element(1, uvec{1, 2, 3, 4}, 1, thickness);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
        CHECK(accu(form_body_force(element, 0)(dof_index(4, 3, 0))) == Approx(thickness));
    }

    SECTION("CSMT3") {
        const std::vector<vec> coor{vec{0., 0., 0.}, vec{2., 0., 0.}, vec{1., 1., 0.}};
        auto D = make_domain();
        add_material(D, 0.);
        add_nodes(D, coor);

        CSMT3 element(1, uvec{1, 2, 3}, 1, thickness);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
        CHECK(accu(form_body_force(element, 0)(dof_index(3, 3, 0))) == Approx(thickness));
    }

    SECTION("SGCMQ") {
        const auto coor = quad_nodes(4);
        auto D = make_domain();
        add_material(D, 0.);
        add_nodes(D, coor);

        SGCMQ element(1, uvec{1, 2, 3, 4}, 1, thickness, -1., 'I');
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
        CHECK(accu(form_body_force(element, 0)(dof_index(4, 3, 0))) == Approx(thickness));
    }
}

TEST_CASE("Axisymmetric consistent mass", "[Element][Element.Axisymmetric]") {
    SECTION("CAX3 on the axis") {
        const std::vector<vec> coor{vec{0., 0.}, vec{2., 0.}, vec{1., 1.}};
        auto D = make_domain();
        add_axisymmetric_material(D);
        add_nodes(D, coor);

        CAX3 element(1, uvec{1, 2, 3}, 1);
        prepare(element, D);

        const auto reference = axisymmetric_triangle_reference_mass(coor, density);
        check_axisymmetric_mass(element, reference, "CAX3 axis mass");
        check_axisymmetric_total_mass(element.get_initial_mass(), 3, density * datum::tau, "CAX3 axis total mass");
    }

    SECTION("CAX3 distorted") {
        const std::vector<vec> coor{vec{1., 0.}, vec{4., .8}, vec{1.8, 2.}};
        auto D = make_domain();
        add_axisymmetric_material(D);
        add_nodes(D, coor);

        CAX3 element(1, uvec{1, 2, 3}, 1);
        prepare(element, D);

        const auto reference = axisymmetric_triangle_reference_mass(coor, density);
        check_axisymmetric_mass(element, reference, "CAX3 distorted mass");
    }

    SECTION("CAX3 zero density") {
        const std::vector<vec> coor{vec{0., 0.}, vec{2., 0.}, vec{1., 1.}};
        auto D = make_domain();
        add_axisymmetric_material(D, 0.);
        add_nodes(D, coor);

        CAX3 element(1, uvec{1, 2, 3}, 1);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
    }

    SECTION("CAX4 on the axis") {
        const std::vector<vec> coor{vec{0., 0.}, vec{2., 0.}, vec{2., 1.}, vec{0., 1.}};
        auto D = make_domain();
        add_axisymmetric_material(D);
        add_nodes(D, coor);

        CAX4 element(1, uvec{1, 2, 3, 4}, 1);
        prepare(element, D);

        const auto reference = axisymmetric_quad_reference_mass(coor, density);
        check_axisymmetric_mass(element, reference, "CAX4 axis mass");
        check_axisymmetric_total_mass(element.get_initial_mass(), 4, 2. * density * datum::tau, "CAX4 axis total mass");
    }

    SECTION("CAX4 distorted") {
        const std::vector<vec> coor{vec{1., 0.}, vec{3., .2}, vec{2.7, 1.5}, vec{1.1, 1.1}};
        auto D = make_domain();
        add_axisymmetric_material(D);
        add_nodes(D, coor);

        CAX4 element(1, uvec{1, 2, 3, 4}, 1);
        prepare(element, D);

        const auto reference = axisymmetric_quad_reference_mass(coor, density);
        check_axisymmetric_mass(element, reference, "CAX4 distorted mass");
    }

    SECTION("CAX4 zero density") {
        const std::vector<vec> coor{vec{0., 0.}, vec{2., 0.}, vec{2., 1.}, vec{0., 1.}};
        auto D = make_domain();
        add_axisymmetric_material(D, 0.);
        add_nodes(D, coor);

        CAX4 element(1, uvec{1, 2, 3, 4}, 1);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
    }

    SECTION("CAX8 straight") {
        const std::vector<vec> coor{vec{1., 0.}, vec{3., 0.}, vec{3., 2.}, vec{1., 2.}, vec{2., 0.}, vec{3., 1.}, vec{2., 2.}, vec{1., 1.}};
        auto D = make_domain();
        add_axisymmetric_material(D);
        add_nodes(D, coor);

        CAX8 element(1, uvec{1, 2, 3, 4, 5, 6, 7, 8}, 1);
        prepare(element, D);

        const auto reference = axisymmetric_quad_reference_mass(coor, density);
        check_axisymmetric_mass(element, reference, "CAX8 straight mass");
        check_axisymmetric_total_mass(element.get_initial_mass(), 8, 8. * density * datum::tau, "CAX8 straight total mass");
    }

    SECTION("CAX8 curved and on the axis") {
        const std::vector<vec> coor{vec{0., 0.}, vec{2., 0.}, vec{2., 2.}, vec{0., 2.}, vec{1., 0.}, vec{2.4, 1.}, vec{1., 2.}, vec{0., 1.}};
        auto D = make_domain();
        add_axisymmetric_material(D);
        add_nodes(D, coor);

        CAX8 element(1, uvec{1, 2, 3, 4, 5, 6, 7, 8}, 1);
        prepare(element, D);

        const auto reference = axisymmetric_quad_reference_mass(coor, density);
        check_axisymmetric_mass(element, reference, "CAX8 curved mass");
    }

    SECTION("CAX8 zero density") {
        const std::vector<vec> coor{vec{1., 0.}, vec{3., 0.}, vec{3., 2.}, vec{1., 2.}, vec{2., 0.}, vec{3., 1.}, vec{2., 2.}, vec{1., 1.}};
        auto D = make_domain();
        add_axisymmetric_material(D, 0.);
        add_nodes(D, coor);

        CAX8 element(1, uvec{1, 2, 3, 4, 5, 6, 7, 8}, 1);
        prepare(element, D);

        CHECK(element.get_initial_mass().is_empty());
        CHECK(element.get_current_mass().is_empty());
    }
}

TEST_CASE("MVLEM consistent mass", "[Element][Element.Beam][Element.Mass]") {
    const MVLEMData data{
        {.4, .8, .6, .2},
        {.2, .25, .3, .15},
        {.05, .1, .08, .15},
        {2400., 2300., 2500., 2200.},
        {7800., 7900., 7600., 8000.}
    };
    constexpr auto shear_density = 3500.;
    constexpr auto shear_height = .4;

    const auto build_element = [&](const shared_ptr<Domain>& D, const std::vector<vec>& coor, const MVLEMData& fibre_data, const double d_shear) {
        add_nodes(D, coor);
        const auto n_fibre = static_cast<unsigned>(fibre_data.width.size());
        uvec concrete_tags(n_fibre), steel_tags(n_fibre);
        for(unsigned I{0}; I < n_fibre; ++I) {
            concrete_tags(I) = I + 1;
            steel_tags(I) = n_fibre + I + 1;
            add_elastic1d_material(D, concrete_tags(I), fibre_data.concrete_density[I], 30000.);
            add_elastic1d_material(D, steel_tags(I), fibre_data.steel_density[I], 200000.);
        }
        const auto shear_tag = 2 * n_fibre + 1;
        add_elastic1d_material(D, shear_tag, d_shear, 1E6);
        return std::make_unique<MVLEM>(1, uvec{1, 2}, fibre_data.width, fibre_data.height, fibre_data.ratio, std::move(concrete_tags), std::move(steel_tags), shear_tag, shear_height);
    };

    SECTION("vertical chord") {
        const std::vector<vec> coor{vec{0., 0.}, vec{0., 3.}};
        auto D = make_domain();
        auto element = build_element(D, coor, data, shear_density);
        prepare(*element, D);

        const auto& M = element->get_initial_mass();
        REQUIRE(M.n_rows == 6);
        REQUIRE(M.n_cols == 6);
        check_symmetry(M);
        check_positive_semidefinite(M);
        CHECK(eig_sym(M).min() > 0.);
        CHECK(rank(M) == 6u);
        CHECK(std::abs(M(1, 2)) > 1E-6);

        const auto reference = mvlem_reference_global_mass(coor, data);
        check_close(M, reference, 1E-11, "MVLEM vertical mass");

        const auto total_mass = mvlem_total_mass(data, 3.);
        for(unsigned I{0}; I < 2; ++I) {
            const auto translation = mvlem_translation_field(I);
            CHECK(dot(translation, M * translation) == Approx(total_mass).epsilon(1E-12));
        }

        for(const auto& origin : {vec{0., 0.}, vec{.7, -1.1}}) {
            const auto rotation = mvlem_rigid_rotation_field(coor, origin);
            const auto inertia = mvlem_reference_rotational_inertia(coor, data, origin);
            CHECK(dot(rotation, M * rotation) == Approx(inertia).epsilon(1E-11));
        }
    }

    SECTION("inclined chord") {
        const std::vector<vec> coor{vec{.7, 1.2}, vec{3.1, 3.0}};
        auto D = make_domain();
        auto element = build_element(D, coor, data, shear_density);
        prepare(*element, D);

        const auto& M = element->get_initial_mass();
        REQUIRE(M.n_rows == 6);
        REQUIRE(M.n_cols == 6);
        check_symmetry(M);
        check_positive_semidefinite(M);
        CHECK(eig_sym(M).min() > 0.);
        CHECK(rank(M) == 6u);

        const auto reference = mvlem_reference_global_mass(coor, data);
        check_close(M, reference, 1E-11, "MVLEM inclined mass");

        const auto total_mass = mvlem_total_mass(data, 3.);
        for(unsigned I{0}; I < 2; ++I) {
            const auto translation = mvlem_translation_field(I);
            CHECK(dot(translation, M * translation) == Approx(total_mass).epsilon(1E-12));
        }

        for(const auto& origin : {vec{0., 0.}, vec{1.9, .4}}) {
            const auto rotation = mvlem_rigid_rotation_field(coor, origin);
            const auto inertia = mvlem_reference_rotational_inertia(coor, data, origin);
            CHECK(dot(rotation, M * rotation) == Approx(inertia).epsilon(1E-11));
        }
    }

    SECTION("zero fibre density") {
        auto zero_data = data;
        std::fill(zero_data.concrete_density.begin(), zero_data.concrete_density.end(), 0.);
        std::fill(zero_data.steel_density.begin(), zero_data.steel_density.end(), 0.);

        const std::vector<vec> coor{vec{0., 0.}, vec{0., 3.}};
        auto D = make_domain();
        auto element = build_element(D, coor, zero_data, shear_density);
        prepare(*element, D);

        CHECK(element->get_initial_mass().is_empty());
        CHECK(element->get_current_mass().is_empty());
    }
}

//! @}
