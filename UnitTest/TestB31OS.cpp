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
#include <Element/Beam/B31OS.h>
#include <Element/Beam/EB31OS.h>
#include <Element/Utility/B3DOSC.h>
#include <Element/Utility/B3DOSL.h>
#include <Material/MaterialOS/ElasticOS.h>
#include <Section/SectionOS/Cell3DOS.h>
#include <Section/SectionOS/Fibre3DOS.h>

TEST_CASE("Open section beam stiffness, inertia and consistent tangent", "[B31OS]") {
    const auto nonlinear = GENERATE(false, true);
    const auto domain = std::make_shared<Domain>(0);
    const auto material = std::make_shared<ElasticOS>(1, 200., .25, 3.);
    REQUIRE(domain->insert(material));
    REQUIRE(SUANPAN_SUCCESS == material->initialize_base(domain));
    REQUIRE(SUANPAN_SUCCESS == material->initialize(domain));
    material->set_initialized(true);

    // Unit cells at (+/-2, +/-1), omega = yz/4, zero warping gradients.
    // A = 4, Iz = 16, Iy = 4, J = sum(y^2 + z^2) = 20, Iw = 1.
    unsigned tag = 0;
    for(const auto y : {-2., 2.})
        for(const auto z : {-1., 1.})
            REQUIRE(domain->insert(std::make_shared<Cell3DOS>(++tag, 1., .25 * y * z, 0., 0., 1, y, z)));
    const auto fibre = std::make_shared<Fibre3DOS>(5, uvec{1, 2, 3, 4});
    REQUIRE(domain->insert(fibre));
    REQUIRE(SUANPAN_SUCCESS == fibre->initialize_base(domain));
    REQUIRE(SUANPAN_SUCCESS == fibre->initialize(domain));
    fibre->set_initialized(true);

    const vec axis{.36, .48, .8};
    const auto near_node = std::make_shared<Node>(1, vec(3, fill::zeros));
    const auto far_node = std::make_shared<Node>(2, vec(2.5 * axis));
    REQUIRE(domain->insert(near_node));
    REQUIRE(domain->insert(far_node));
    if(nonlinear) REQUIRE(domain->insert(std::make_shared<B3DOSC>(1, vec{0., 0., 1.})));
    else REQUIRE(domain->insert(std::make_shared<B3DOSL>(1, vec{0., 0., 1.})));

    const auto beam = std::make_shared<B31OS>(1, uvec{1, 2}, 5, 1, 6, nonlinear);
    const auto elastic = std::make_shared<EB31OS>(2, uvec{1, 2}, vec{200., 80., 4., 16., 4., 20., 1.}, 1, nonlinear);
    REQUIRE(domain->insert(beam));
    REQUIRE(domain->insert(elastic));
    REQUIRE(SUANPAN_SUCCESS == beam->initialize_base(domain));
    REQUIRE(SUANPAN_SUCCESS == elastic->initialize_base(domain));
    near_node->initialize(domain);
    far_node->initialize(domain);
    REQUIRE(SUANPAN_SUCCESS == beam->initialize(domain));
    REQUIRE(SUANPAN_SUCCESS == elastic->initialize(domain));
    const mat initial = elastic->get_initial_stiffness();
    REQUIRE(approx_equal(beam->get_initial_stiffness(), initial, "absdiff", 1E-9));

    const auto& mass = beam->get_initial_mass();
    vec translation(14, fill::zeros);
    translation.head(3) = axis;
    translation.subvec(7, 9) = axis;
    REQUIRE(approx_equal(mass * translation, 15. * translation, "absdiff", 1E-12));
    REQUIRE(norm(mass.row(6)) == 0.);
    REQUIRE(norm(mass.row(13)) == 0.);

    const vec state{.01, -.02, .03, -.04, .05, .02, .03, -.01, .015, .025, .035, -.02, .04, -.015};
    const auto response = [&](const vec& displacement) {
        near_node->update_trial_displacement(displacement.head(7));
        far_node->update_trial_displacement(displacement.tail(7));
        REQUIRE(SUANPAN_SUCCESS == beam->update_status());
        return beam->get_trial_resistance();
    };
    response(state);
    REQUIRE(SUANPAN_SUCCESS == elastic->update_status());
    REQUIRE(approx_equal(elastic->get_initial_stiffness(), initial, "absdiff", 1E-12));
    if(nonlinear) REQUIRE(norm(elastic->get_trial_stiffness() - initial, "inf") > 1.);

    mat tangent = beam->get_trial_stiffness();
    if(nonlinear) tangent += beam->get_trial_geometry();
    // Perturb one incremental rotation at a time and undo it before changing axes.
    constexpr double step = 1E-6;
    for(unsigned i = 0; i < 14; ++i) {
        CAPTURE(i, nonlinear);
        vec delta(14, fill::zeros);
        delta(i) = step;
        const vec plus = response(state + delta);
        const vec minus = response(state - delta);
        response(state);
        REQUIRE(approx_equal((plus - minus) / (2. * step), tangent.col(i), "absdiff", 1E-5));
    }

    REQUIRE(SUANPAN_SUCCESS == beam->commit_status());
    const auto strain = beam->record(OutputType::E);
    REQUIRE(strain.size() == 6);
    REQUIRE(strain.front().n_elem == 12);
    REQUIRE(Approx(state(6)) == strain.front()(6));
    REQUIRE(Approx(state(13)) == strain.back()(6));
}

TEST_CASE("Open section cell under combined bending, twist and warping", "[B31OS][Section]") {
    const auto domain = std::make_shared<Domain>(0);
    const auto material = std::make_shared<ElasticOS>(1, 200., .25);
    REQUIRE(domain->insert(material));
    REQUIRE(SUANPAN_SUCCESS == material->initialize_base(domain));
    REQUIRE(SUANPAN_SUCCESS == material->initialize(domain));
    material->set_initialized(true);
    Cell3DOS cell(1, 2., .5, .25, -.5, 1, 2., -1.);
    REQUIRE(SUANPAN_SUCCESS == cell.initialize_base(domain));
    REQUIRE(SUANPAN_SUCCESS == cell.initialize(domain));

    const vec state{.01, .02, -.01, .03, -.04, .05, .06, -.02, .1, -.1, .2, -.2};
    REQUIRE(SUANPAN_SUCCESS == cell.update_trial_status(state));
    const mat tangent = cell.get_trial_stiffness() + cell.get_trial_geometry();
    REQUIRE(SUANPAN_SUCCESS == cell.commit_status());
    // Opposite end rotations produce linear slopes, with mean square equal to one third of the end value squared.
    // To first order in twist the cell moves from (2,-1) to (2.05,-.9).
    const auto strain = .01 + (.1 * .1 + .2 * .2) / 6. - 2.05 * .03 - .9 * .04 + .5 * 5. * .06 * .06 - .5 * .02;
    const auto axial = 400. * strain;
    const auto torque = 160. * .06 * (1.25 * 1.25 + 1.5 * 1.5);
    const vec resultants{axial, -2. * axial, -axial, 5. * axial, .5 * axial, torque};
    const auto force = cell.record(OutputType::S).at(0);
    CHECK(approx_equal(force, resultants, "absdiff", 1E-12));
    REQUIRE(Approx(cell.get_current_resistance()(6)) == force(5) + state(6) * force(3));

    constexpr double step = 1E-6;
    for(unsigned i = 0; i < state.n_elem; ++i) {
        CAPTURE(i);
        vec delta(12, fill::zeros);
        delta(i) = step;
        REQUIRE(SUANPAN_SUCCESS == cell.update_trial_status(state + delta));
        const vec plus = cell.get_trial_resistance();
        REQUIRE(SUANPAN_SUCCESS == cell.update_trial_status(state - delta));
        const vec minus = cell.get_trial_resistance();
        REQUIRE(approx_equal((plus - minus) / (2. * step), tangent.col(i), "absdiff", 1E-7));
    }
    REQUIRE(approx_equal(cell.record(OutputType::E).at(0), state, "absdiff", 1E-12));
    REQUIRE(SUANPAN_SUCCESS == cell.reset_status());
    REQUIRE(approx_equal(cell.get_trial_stiffness() + cell.get_trial_geometry(), tangent, "absdiff", 1E-12));
}

TEST_CASE("Open section cell on the reference axis retains shear torque", "[B31OS][Section]") {
    const auto domain = std::make_shared<Domain>(0);
    const auto material = std::make_shared<ElasticOS>(1, 250., .25);
    REQUIRE(domain->insert(material));
    REQUIRE(SUANPAN_SUCCESS == material->initialize_base(domain));
    REQUIRE(SUANPAN_SUCCESS == material->initialize(domain));
    material->set_initialized(true);
    Cell3DOS cell(1, 1., 0., 2., 3., 1, 0., 0.);
    REQUIRE(SUANPAN_SUCCESS == cell.initialize_base(domain));
    REQUIRE(SUANPAN_SUCCESS == cell.initialize(domain));

    vec state(12, fill::zeros);
    state(6) = .01;
    REQUIRE(SUANPAN_SUCCESS == cell.update_trial_status(state));
    REQUIRE(SUANPAN_SUCCESS == cell.commit_status());
    const auto force = cell.record(OutputType::S).at(0);
    REQUIRE(force(3) == 0.);
    // G = 100, so the shear stresses are 2 and 3.
    CHECK(Approx(13.) == force(5));
    REQUIRE(Approx(cell.get_current_resistance()(6)) == force(5) + state(6) * force(3));
}
