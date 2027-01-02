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

#include "CatchHeader.h"

#include <Domain/Domain.h>
#include <Element/Beam/B21H.h>
#include <Element/Beam/MVLEM.h>
#include <Element/Cube/C3D20.h>
#include <Element/ElementParser.h>
#include <Element/ElementUtility.h>
#include <Element/Utility/Axial.h>
#include <Element/Visualisation/Planar.h>
#include <Material/Material1D/Elastic/Elastic1D.h>
#include <Material/Material2D/Elastic/Elastic2D.h>
#include <Material/Material3D/Elastic/IsotropicElastic3D.h>
#include <Section/Section2D/Rectangle2D.h>
#include <Toolbox/shape.h>

namespace {
    struct StiffnessFixture {
        shared_ptr<Domain> domain = std::make_shared<Domain>(1);
        shared_ptr<Element> element;

        StiffnessFixture(const mat& coordinate, const std::string& type, const std::string& options = "", const bool solid = false) {
            shared_ptr<Material> material;
            if(solid) material = std::make_shared<IsotropicElastic3D>(1, 1000., .25, 0.);
            else material = std::make_shared<Elastic2D>(1, 1000., .25, 0.);
            REQUIRE(domain->insert(material));
            REQUIRE(material->initialize_base(domain) == SUANPAN_SUCCESS);
            REQUIRE(material->initialize(domain) == SUANPAN_SUCCESS);
            material->set_initialized(true);

            std::ostringstream input;
            const bool patch = type.starts_with("Patch");
            input << type << " 1";
            if(patch) input << " -node";
            for(unsigned I{0}; I < coordinate.n_rows; ++I) {
                REQUIRE(domain->insert(std::make_shared<Node>(I + 1, vec(coordinate.row(I).t()))));
                input << ' ' << I + 1;
            }
            if(patch) input << " -material";
            input << " 1" << options;
            std::istringstream command(input.str());
            REQUIRE(suanpan::parser::create_new_element(domain, command) == SUANPAN_SUCCESS);
            element = domain->get<Element>(1u);
            REQUIRE(element);
            REQUIRE(element->initialize_base(domain) == SUANPAN_SUCCESS);
            REQUIRE(element->initialize(domain) == SUANPAN_SUCCESS);
            for(unsigned I{1}; I <= coordinate.n_rows; ++I) domain->get<Node>(I)->initialize(domain);
        }

        void check(const unsigned points, const unsigned expected_rank) const {
            REQUIRE(element->record(OutputType::S).size() == points);
            const auto& stiffness = element->get_initial_stiffness();
            REQUIRE(rank(stiffness, 1E-8) == expected_rank);
            REQUIRE(element->update_status() == SUANPAN_SUCCESS);
            REQUIRE(arma::approx_equal(stiffness, element->get_trial_stiffness(), "absdiff", 1E-9));
        }
    };
} // namespace

TEST_CASE("Solid stiffness quadrature and rigid body modes", "[Element.Stiffness]") {
    const auto brick = suanpan::geometry::hex_node();
    StiffnessFixture(brick, "C3D8", "", true).check(8, 18);
    StiffnessFixture(brick, "C3D8", " I", true).check(6, 18);
    StiffnessFixture(brick, "C3D8R", "", true).check(1, 18);
    StiffnessFixture(brick, "C3D8I", "", true).check(8, 18);

    const auto quadratic = suanpan::geometry::hex_node(20);
    const StiffnessFixture full(quadratic, "C3D20", "", true);
    full.check(27, 54);
    StiffnessFixture(quadratic, "C3D20", " true", true).check(14, 54);
    C3D20 direct(2, regspace<uvec>(1, 20), 1);
    REQUIRE(direct.initialize_base(full.domain) == SUANPAN_SUCCESS);
    REQUIRE(direct.initialize(full.domain) == SUANPAN_SUCCESS);
    REQUIRE(direct.record(OutputType::S).size() == 27);
}

TEST_CASE("C3D8 stabilizes only modes missed by its quadrature", "[Element.Stiffness]") {
    const auto brick = suanpan::geometry::hex_node();
    for(const auto& [scheme, modes] : std::vector<std::pair<std::string, unsigned>>{{" G", 0}, {" I", 3}, {" R", 12}}) {
        CAPTURE(scheme);
        const StiffnessFixture plain(brick, "C3D8", scheme + " false 0", true);
        const StiffnessFixture stabilized(brick, "C3D8", scheme + " false 1", true);
        const mat correction = stabilized.element->get_initial_stiffness() - plain.element->get_initial_stiffness();
        REQUIRE(rank(correction, 1E-8) == modes);
        REQUIRE(rank(plain.element->get_initial_stiffness(), 1E-8) == 18 - modes);

        vec displacement(24, fill::zeros);
        for(unsigned I{0}; I < 8; ++I) {
            displacement(3 * I) = prod(brick.row(I));
            stabilized.domain->get<Node>(I + 1)->update_trial_displacement(displacement.subvec(3 * I, 3 * I + 2));
        }
        REQUIRE(stabilized.element->update_status() == SUANPAN_SUCCESS);
        REQUIRE(arma::approx_equal(stabilized.element->get_trial_resistance(), stabilized.element->get_initial_stiffness() * displacement, "absdiff", 1E-9));
    }
}

TEST_CASE("Membrane stiffness quadrature and rigid body modes", "[Element.Stiffness]") {
    StiffnessFixture(suanpan::geometry::quad_node(), "CP4R").check(1, 5);
    StiffnessFixture(suanpan::geometry::quad_node(5), "CP5").check(9, 7);
    StiffnessFixture(suanpan::geometry::quad_node(7), "CP7").check(9, 11);
    const auto quadratic = suanpan::geometry::quad_node(8);
    StiffnessFixture(quadratic, "CP8").check(9, 13);
    StiffnessFixture(quadratic, "CP8", " 1 true").check(5, 13);
    StiffnessFixture(quadratic, "CPE8R").check(5, 13);
}

TEST_CASE("Plate shear resists hourglass deflection and admits pure bending", "[Element.Stiffness]") {
    const auto quad = suanpan::geometry::quad_node();
    StiffnessFixture(quad, "Mindlin", " 0.1 1").check(8, 9);
    StiffnessFixture(quad, "DKT4", " 0.1 1").check(18, 9);

    const mat distorted{{0., 0.}, {2., .3}, {1.8, 1.5}, {.1, 1.}};
    const mat shear = suanpan::element::quad_shear_stiffness(distorted);
    vec bending(12, fill::zeros), hourglass(12, fill::zeros);
    for(unsigned I{0}; I < 4; ++I) {
        const auto x = distorted(I, 0);
        bending(3 * I) = .5 * x * x;
        bending(3 * I + 2) = x;
        hourglass(3 * I) = I % 2 == 0 ? 1. : -1.;
    }
    REQUIRE(norm(shear * bending) < 1E-12);
    REQUIRE(dot(hourglass, shear * hourglass) > 1.);
}

TEST_CASE("Simplex phase-field stiffness integrates the product of shape functions", "[Element.Stiffness]") {
    for(unsigned n : {3u, 4u}) {
        mat coordinate(n, n - 1, fill::zeros);
        coordinate.tail_rows(n - 1).eye();
        const StiffnessFixture fixture(coordinate, n == 3 ? "DCP3M" : "DC3D4M", " 1 1", n == 4);
        const auto measure = n == 3 ? .5 : 1. / 6.;
        const auto& stiffness = fixture.element->get_initial_stiffness();
        // The last two shape gradients are orthogonal on the unit simplex.
        REQUIRE(std::abs(stiffness(n * n - 1, n * n - n - 1) - measure / (n * (n + 1))) < 1E-12);
        REQUIRE(fixture.element->update_status() == SUANPAN_SUCCESS);
        REQUIRE(arma::approx_equal(stiffness, fixture.element->get_trial_stiffness(), "absdiff", 1E-9));

        // Check the coupled tangent against a centered difference at nonuniform damage.
        const auto resistance = [&](const double increment) {
            for(unsigned I{0}; I < n; ++I) {
                vec state(n, fill::zeros);
                state(0) = .01 * coordinate(I, 0);
                state(n - 1) = .1 * (I + 1);
                if(I == 0) state(n - 1) += increment;
                fixture.domain->get<Node>(I + 1)->update_trial_displacement(std::move(state));
            }
            REQUIRE(fixture.element->update_status() == SUANPAN_SUCCESS);
            return fixture.element->get_trial_resistance();
        };
        const vec plus = resistance(1E-6);
        const vec minus = resistance(-1E-6);
        resistance(0.);
        REQUIRE(norm((plus - minus) / 2E-6 - fixture.element->get_trial_stiffness().col(n - 1)) < 1E-8);
    }
}

TEST_CASE("Drilling and shell integration schemes", "[Element.Stiffness]") {
    const auto quad = suanpan::geometry::quad_node();
    for(const auto& [type, points] : std::vector<std::pair<std::string, unsigned>>{{"GQ12", 9}, {"GCMQ", 9}, {"GCMQL", 9}, {"SGCMQL", 9}, {"GCMQI", 5}, {"SGCMQI", 5}}) {
        CAPTURE(type);
        const StiffnessFixture fixture(quad, type);
        REQUIRE(fixture.element->record(OutputType::S).size() == points);
    }
    const mat shell = join_rows(quad, zeros<vec>(4));
    for(const auto* type : {"S4", "SGCMS"}) {
        CAPTURE(type);
        const StiffnessFixture fixture(shell, type, " 0.1");
        REQUIRE(fixture.element->record(OutputType::S).size() == 27);
        REQUIRE(fixture.element->update_status() == SUANPAN_SUCCESS);
        REQUIRE(arma::approx_equal(fixture.element->get_initial_stiffness(), fixture.element->get_trial_stiffness(), "absdiff", 1E-9));
    }
}

TEST_CASE("Quadratic patches integrate each knot span at degree plus one", "[Element.Stiffness]") {
    const std::string knots = " -knotx 0 0 0 1 1 1 -knoty 0 0 0 1 1 1";
    mat quad(9, 3, fill::ones), cube(27, 4, fill::ones);
    for(unsigned K{0}; K < 3; ++K)
        for(unsigned J{0}; J < 3; ++J)
            for(unsigned I{0}; I < 3; ++I) {
                const auto index = I + 3 * J + 9 * K;
                cube(index, 0) = static_cast<double>(I);
                cube(index, 1) = static_cast<double>(J);
                cube(index, 2) = static_cast<double>(K);
            }
    quad.head_cols(2) = cube.submat(0, 0, 8, 1);
    StiffnessFixture(quad, "PatchQuad", knots).check(9, 15);
    StiffnessFixture(cube, "PatchCube", knots + " -knotz 0 0 0 1 1 1", true).check(27, 75);
}

TEST_CASE("GCMQ and SGCMQ Lobatto stiffness preserves rank and constant strain response", "[Element.Stiffness]") {
    for(const auto& quad : {suanpan::geometry::quad_node(), mat{{0., 0.}, {2., .4}, {2.6, 1.4}, {.6, 1.}}, mat{{0., 0.}, {2., .4}, {2.5, 1.5}, {.6, 1.}}}) {
        for(const std::string type : {"GCMQ", "SGCMQ"}) {
            CAPTURE(type, quad);
            const StiffnessFixture gauss(quad, type + "G"), lobatto(quad, type + "L");
            const auto& reference = gauss.element->get_initial_stiffness();
            lobatto.check(9, rank(reference, 1E-8));

            // Both rules integrate uniform extension, but differ on quartic drilling terms.
            vec extension(12, fill::zeros);
            for(unsigned I{0}; I < 4; ++I) extension(3 * I) = quad(I, 0);
            const mat difference = lobatto.element->get_initial_stiffness() - reference;
            REQUIRE(norm(difference * extension) < 1E-9);
            REQUIRE(norm(difference, "fro") > 1E-9);
        }
    }
}

TEST_CASE("Continuum elements preserve committed integration point stresses", "[Element][Element.State]") {
    for(const bool solid : {false, true}) {
        CAPTURE(solid);
        const auto coordinates = solid ? suanpan::geometry::hex_node() : suanpan::geometry::quad_node();
        const StiffnessFixture fixture(coordinates, solid ? "C3D8" : "CP4", "", solid);
        const auto& element = fixture.element;
        const auto dim = coordinates.n_cols;
        const vec displacement = square(linspace<vec>(0., .1, coordinates.n_elem));
        const auto apply = [&](const vec& state) {
            for(uword i = 0; i < coordinates.n_rows; ++i)
                fixture.domain->get<Node>(i + 1)->update_trial_displacement(state.subvec(dim * i, dim * (i + 1) - 1));
            REQUIRE(element->update_status() == SUANPAN_SUCCESS);
            REQUIRE(approx_equal(element->get_trial_resistance(), element->get_initial_stiffness() * state, "absdiff", 1E-10));
        };

        apply(displacement);
        REQUIRE(element->commit_status() == SUANPAN_SUCCESS);
        const auto committed = element->record(OutputType::S);
        REQUIRE(committed.size() == coordinates.n_rows);
        REQUIRE(norm(committed.front() - committed.back()) > 1E-6);

        apply(-displacement);
        REQUIRE(element->reset_status() == SUANPAN_SUCCESS);
        REQUIRE(element->commit_status() == SUANPAN_SUCCESS);
        const auto restored = element->record(OutputType::S);
        REQUIRE(restored.size() == committed.size());
        for(size_t i = 0; i < committed.size(); ++i)
            REQUIRE(approx_equal(restored[i], committed[i], "absdiff", 1E-12));

        REQUIRE(element->clear_status() == SUANPAN_SUCCESS);
        const auto cleared = element->record(OutputType::S);
        REQUIRE(cleared.size() == committed.size());
        for(const auto& stress : cleared) REQUIRE(norm(stress) < 1E-12);
    }
}

TEST_CASE("Continuum strain matrices use engineering shear and nodal displacement order", "[Element.Stiffness]") {
    const mat gradient{{1., -1.}, {2., -2.}, {3., -3.}};
    const vec plane = suanpan::element::form_plane_b_matrix(gradient.head_rows(2)) * vec{4., 7., 2., 4.};
    REQUIRE(approx_equal(plane, vec{2., 6., 7.}, "absdiff", 1E-12));
    const vec solid = suanpan::element::form_solid_b_matrix(gradient) * vec{4., 7., 6., 2., 4., 1.};
    REQUIRE(approx_equal(solid, vec{2., 6., 15., 7., 19., 11.}, "absdiff", 1E-12));
}

TEST_CASE("B21H records the committed axial deformation at hinges and interior sections", "[Element][Element.State]") {
    const auto domain = std::make_shared<Domain>(1);
    const auto material = std::make_shared<Elastic1D>(1, 1000., 0.);
    REQUIRE(domain->insert(material));
    REQUIRE(material->initialize(domain) == SUANPAN_SUCCESS);
    material->set_initialized(true);
    const auto section = std::make_shared<Rectangle2D>(1, 1., 1., 1);
    REQUIRE(domain->insert(section));
    REQUIRE(section->initialize_base(domain) == SUANPAN_SUCCESS);
    REQUIRE(section->initialize(domain) == SUANPAN_SUCCESS);
    section->set_initialized(true);
    REQUIRE(domain->insert(std::make_shared<Node>(1, vec{0., 0.})));
    REQUIRE(domain->insert(std::make_shared<Node>(2, vec{2., 0.})));

    B21H beam(1, uvec{1, 2}, 1);
    REQUIRE(beam.initialize_base(domain) == SUANPAN_SUCCESS);
    REQUIRE(beam.initialize(domain) == SUANPAN_SUCCESS);
    for(unsigned i : {1u, 2u}) domain->get<Node>(i)->initialize(domain);

    const auto apply = [&](const double extension) {
        domain->get<Node>(2u)->update_trial_displacement(vec{extension, 0., 0.});
        REQUIRE(beam.update_status() == SUANPAN_SUCCESS);
    };
    const auto check = [&](const double strain) {
        const auto deformation = beam.record(OutputType::E);
        REQUIRE(deformation.size() == 6);
        for(const auto& value : deformation) REQUIRE(std::abs(value(0) - strain) < 1E-12);
    };

    apply(.02);
    REQUIRE(beam.commit_status() == SUANPAN_SUCCESS);
    check(.01);
    apply(.04);
    REQUIRE(beam.reset_status() == SUANPAN_SUCCESS);
    REQUIRE(beam.commit_status() == SUANPAN_SUCCESS);
    check(.01);
    REQUIRE(beam.clear_status() == SUANPAN_SUCCESS);
    check(0.);
}

TEST_CASE("Corotational truss axial tangent follows area and strain switches", "[Element][Element.Stiffness]") {
    for(const unsigned dim : {2u, 3u})
        for(const bool volume : {false, true})
            for(const bool logarithmic : {false, true}) {
                CAPTURE(dim, volume, logarithmic);
                const auto domain = std::make_shared<Domain>(1);
                const auto material = std::make_shared<Elastic1D>(1, 1000., 0.);
                REQUIRE(domain->insert(material));
                REQUIRE(material->initialize(domain) == SUANPAN_SUCCESS);
                material->set_initialized(true);
                REQUIRE(domain->insert(std::make_shared<Node>(1, vec(dim, fill::zeros))));
                REQUIRE(domain->insert(std::make_shared<Node>(2, dim == 2 ? vec{2., 0.} : vec{2., 0., 0.})));
                std::istringstream command(std::string(dim == 2 ? "T2D2" : "T3D2") + " 1 1 2 1 3 true " + (volume ? "true " : "false ") + (logarithmic ? "true" : "false"));
                REQUIRE(suanpan::parser::create_new_element(domain, command) == SUANPAN_SUCCESS);
                const auto& truss = domain->get<Element>(1u);
                REQUIRE(truss);
                REQUIRE(truss->initialize_base(domain) == SUANPAN_SUCCESS);
                for(unsigned i : {1u, 2u}) domain->get<Node>(i)->initialize(domain);
                REQUIRE(truss->initialize(domain) == SUANPAN_SUCCESS);

                const auto force = [&](const double extension) {
                    vec displacement(dim, fill::zeros);
                    displacement(0) = extension;
                    domain->get<Node>(2u)->update_trial_displacement(std::move(displacement));
                    REQUIRE(truss->update_status() == SUANPAN_SUCCESS);
                    return truss->get_trial_resistance()(dim);
                };
                const auto expected = 3000. * (logarithmic ? std::log(1.1) : .1) / (volume ? 1.1 : 1.);
                REQUIRE(std::abs(force(.2) - expected) < 1E-9);
                const auto tangent = truss->get_trial_stiffness()(dim, dim);
                const auto upper = force(.2 + 1E-6);
                const auto lower = force(.2 - 1E-6);
                REQUIRE(std::abs((upper - lower) / 2E-6 - tangent) < 1E-5);
            }
}

TEST_CASE("Axial projections balance nodal forces in two and three dimensions", "[Element][Element.Stiffness]") {
    for(const auto& axis : {vec{.6, .8}, vec{2. / 3., -2. / 3., 1. / 3.}}) {
        const vec projection = join_cols(-axis, axis);
        const vec motion = linspace<vec>(-2., 1., projection.n_elem);
        const auto extension = suanpan::element::axial_motion(axis, motion);
        REQUIRE(std::abs(extension - dot(projection, motion)) < 1E-12);

        mat stiffness;
        vec force;
        suanpan::element::assemble_axial_matrix(stiffness, axis, mat(1, 1, fill::value(5.)));
        suanpan::element::assemble_axial_force(force, axis, vec{5. * extension});
        REQUIRE(approx_equal(stiffness, 5. * projection * projection.t(), "absdiff", 1E-12));
        REQUIRE(approx_equal(force, stiffness * motion, "absdiff", 1E-12));
    }
}

TEST_CASE("Planar visualization preserves nodal translations and rotation about z", "[Element][Element.Output]") {
    const mat expected{{1., 4.}, {2., 5.}, {0., 0.}, {0., 0.}, {0., 0.}, {3., 6.}};
    REQUIRE(approx_equal(suanpan::element::expand_planar_dofs(vec{1., 2., 3., 4., 5., 6.}), expected, "absdiff", 0.));
}

namespace {
    class RejectTrial final : public Material1D::Clone<RejectTrial> {
    public:
        explicit RejectTrial(const unsigned tag)
            : Material1D::Clone<RejectTrial>(tag, 0.) {}

        int initialize(const shared_ptr<DomainBase>&) override {
            initial_stiffness = 1000.;
            ConstantStiffness(this);
            return SUANPAN_SUCCESS;
        }

        int update_trial_status(const vec&) override { return SUANPAN_FAIL; }
    };
} // namespace

TEST_CASE("MVLEM propagates fibre and shear failures and assembles the elastic tangent", "[Element][Element.Beam]") {
    for(unsigned rejected = 0; rejected <= 4; ++rejected) {
        CAPTURE(rejected);
        const auto domain = std::make_shared<Domain>(1);
        for(unsigned tag = 1; tag <= 3; ++tag) {
            shared_ptr<Material> material;
            if(tag == rejected) material = std::make_shared<RejectTrial>(tag);
            else material = std::make_shared<Elastic1D>(tag, 1000. * tag, 0.);
            REQUIRE(domain->insert(material));
            REQUIRE(material->initialize(domain) == SUANPAN_SUCCESS);
            material->set_initialized(true);
        }
        REQUIRE(domain->insert(std::make_shared<Node>(1, vec{0., 0.})));
        REQUIRE(domain->insert(std::make_shared<Node>(2, vec{3., 4.})));
        MVLEM wall(1, uvec{1, 2}, {1., 2.}, {.2, .3}, {.1, .2}, uvec{1, 1}, uvec{2, 2}, rejected == 4 ? 4 : 3, .4);
        REQUIRE(wall.initialize_base(domain) == SUANPAN_SUCCESS);
        if(rejected == 4) {
            REQUIRE(wall.initialize(domain) == SUANPAN_FAIL);
            continue;
        }
        REQUIRE(wall.initialize(domain) == SUANPAN_SUCCESS);
        for(unsigned i : {1u, 2u}) domain->get<Node>(i)->initialize(domain);
        const vec displacement{.01, .02, -.03, .04, -.05, .06};
        domain->get<Node>(1u)->update_trial_displacement(displacement.head(3));
        domain->get<Node>(2u)->update_trial_displacement(displacement.tail(3));
        if(rejected != 0) {
            REQUIRE(wall.update_status() == SUANPAN_FAIL);
            continue;
        }
        REQUIRE(wall.update_status() == SUANPAN_SUCCESS);
        REQUIRE(approx_equal(wall.get_trial_stiffness(), wall.get_initial_stiffness(), "absdiff", 1E-10));
        REQUIRE(approx_equal(wall.get_trial_resistance(), wall.get_initial_stiffness() * displacement, "absdiff", 1E-10));
    }
}

TEST_CASE("Total Lagrangian strain and geometric stiffness", "[Element.Stiffness]") {
    const auto check = []<unsigned D>() {
        const mat pn = join_rows(-ones(D, 1), eye(D, D));
        mat B;
        suanpan::element::form_nonlinear_b_matrix<D>(B, eye(D, D), pn);
        const mat linear(D == 2 ? suanpan::element::form_plane_b_matrix(pn) : suanpan::element::form_solid_b_matrix(pn));
        REQUIRE(approx_equal(B, linear, "absdiff", 1E-14));

        mat displacement(D, D + 1, fill::zeros);
        displacement.submat(0, 1, 1, 2) = mat{{-1., -1.}, {1., -1.}};
        REQUIRE(norm(suanpan::element::form_green_strain<D>(B, displacement, pn)) < 1E-14);

        displacement = reshape(linspace<vec>(-.12, .17, pn.n_elem), D, D + 1);
        const vec strain = suanpan::element::form_green_strain<D>(B, displacement, pn);
        constexpr auto h = 1E-6;
        mat scratch;
        for(uword i = 0; i < displacement.n_elem; ++i) {
            mat step(D, D + 1, fill::zeros);
            step(i) = h;
            const auto plus = suanpan::element::form_green_strain<D>(scratch, displacement + step, pn);
            const auto minus = suanpan::element::form_green_strain<D>(scratch, displacement - step, pn);
            REQUIRE(approx_equal(B.col(i), (plus - minus) / (2. * h), "absdiff", 1E-9));
        }

        const vec stress = linspace<vec>(-2., 3., strain.n_elem);
        mat geometry(B.n_cols, B.n_cols, fill::zeros);
        suanpan::element::accumulate_geometric_stiffness<D>(geometry, pn, stress, .5);
        suanpan::element::accumulate_geometric_stiffness<D>(geometry, pn, stress, 2.);
        REQUIRE(approx_equal(geometry, 2.5 * kron(pn.t() * suanpan::tensor::stress::to_tensor(stress) * pn, eye(D, D)), "absdiff", 1E-13));
    };

    check.operator()<2>();
    check.operator()<3>();
}

TEST_CASE("Total Lagrangian tangent differentiates internal resistance", "[Element.Stiffness]") {
    const auto check = [](const mat& coordinate, const std::string& type, const std::string& options) {
        CAPTURE(type);
        const auto dim = coordinate.n_cols;
        const StiffnessFixture fixture(coordinate, type, options, dim == 3);
        const auto& element = fixture.element;
        REQUIRE(element->is_nlgeom());
        const auto resistance = [&](const vec& u) {
            for(unsigned i = 0; i < coordinate.n_rows; ++i) fixture.domain->get<Node>(i + 1)->update_trial_displacement(u.subvec(i * dim, (i + 1) * dim - 1));
            REQUIRE(element->update_status() == SUANPAN_SUCCESS);
            return element->get_trial_resistance();
        };

        const vec indices = regspace<vec>(1, static_cast<double>(coordinate.n_elem));
        const vec u = .07 * sin(indices);
        const vec direction = cos(indices);
        constexpr auto h = 1E-6;
        const vec plus = resistance(u + h * direction);
        const vec minus = resistance(u - h * direction);
        resistance(u);
        const vec tangent = (element->get_trial_stiffness() + element->get_trial_geometry()) * direction;
        REQUIRE(norm((plus - minus) / (2. * h) - tangent) < 1E-8 * norm(tangent));
    };

    check({{0., 0.}, {1., 0.}, {0., 1.}}, "CP3", " .7 true");
    check(suanpan::geometry::quad_node(), "CP4", " .7 true true");
    check(suanpan::geometry::quad_node(5), "CP5", " .7 true");
    check({{0., 0.}, {1., 0.}, {0., 1.}, {.5, 0.}, {.5, .5}, {0., .5}}, "CP6", " .7 true");
    check(suanpan::geometry::quad_node(7), "CP7", " .7 true");
    check(suanpan::geometry::quad_node(8), "CP8", " .7 false true");
    check({{0., 0., 0.}, {1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}, "C3D4", " true");
    check(suanpan::geometry::hex_node(), "C3D8", " R true");
    check(suanpan::geometry::hex_node(20), "C3D20", " false true");
}
