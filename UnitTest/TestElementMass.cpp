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
 * @brief Tests for the consistent mass and body force of plate and shell elements.
 *
 * @author tlc
 * @date 29/12/2026
 * @version 0.1.0
 * @addtogroup UnitTest
 * @{
 */

#include "CatchHeader.h"

#include <Domain/Domain.h>
#include <Domain/Node.h>
#include <Element/Cube/Nonlocal/NonlocalC3D8.h>
#include <Element/Cube/PFM/DC3D4.h>
#include <Element/Cube/PFM/DC3D8.h>
#include <Element/Membrane/Nonlocal/NonlocalCP4.h>
#include <Element/Membrane/PFM/DCP3.h>
#include <Element/Membrane/PFM/DCP4.h>
#include <Element/Plate/DKT3.h>
#include <Element/Plate/DKT4.h>
#include <Element/Plate/Mindlin.h>
#include <Element/Shell/DKTS3.h>
#include <Element/Shell/S4.h>
#include <Element/Shell/SGCMS.h>
#include <Material/Material2D/Elastic/Elastic2D.h>
#include <Material/Material2D/Wrapper/PlaneStress.h>
#include <Material/Material3D/Elastic/IsotropicElastic3D.h>
#include <Material/Material3D/Nonlocal/NonlocalIsotropicElastic3D.h>
#include <algorithm>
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

    vec uniform_translation(const unsigned n_node, const unsigned n_dof, const unsigned dof) {
        vec field(n_node * n_dof, fill::zeros);
        for(unsigned I{0}; I < n_node; ++I) field(I * n_dof + dof) = 1.;
        return field;
    }

    vec uniform_rotation(const unsigned n_node, const unsigned n_dof, const vec& axis) {
        vec field(n_node * n_dof, fill::zeros);
        for(unsigned I{0}; I < n_node; ++I) field(span(I * n_dof + 3, I * n_dof + 5)) = axis;
        return field;
    }

    vec rigid_rotation(const std::vector<vec>& coor, const vec& axis, const vec& origin) {
        vec field(6 * coor.size(), fill::zeros);
        for(unsigned I{0}; I < coor.size(); ++I) {
            const auto base = 6u * I;
            field(span(base, base + 2)) = cross(axis, coor[I] - origin);
            field(span(base + 3, base + 5)) = axis;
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
        for(unsigned K{0}; K < 3; ++K)
            if(K != direction) check_zero(norm(load(dof_index(n_node, 6, K))));
        check_zero(norm(load(dof_index(n_node, 6, 3))));
        check_zero(norm(load(dof_index(n_node, 6, 4))));
        const vec theta_z = load(dof_index(n_node, 6, 5));
        if(direction < 2) {
            CHECK(norm(theta_z) > 1E-8);
            check_zero(accu(theta_z));
        }
        else check_zero(norm(theta_z));
    }

    mat flat_quad_drilling_mass() {
        mat M{{1., -.25, -.5, -.25}, {-.25, 1., -.25, -.5}, {-.5, -.25, 1., -.25}, {-.25, -.5, -.25, 1.}};
        return M *= 1. / 360.;
    }
} // namespace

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

//! @}
