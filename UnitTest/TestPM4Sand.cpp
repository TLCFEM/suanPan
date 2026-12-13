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
 * @file TestPM4Sand.cpp
 * @brief Tests for the PM4Sand sand plasticity model.
 *
 * @author tlc
 * @date 13/12/2026
 * @version 0.1.0
 * @addtogroup UnitTest
 * @{
 */

#include "MaterialTest.h"

#include <Material/Material3D/Sand/PM4Sand.h>
#include <Toolbox/tensor.h>

namespace {
    unique_ptr<PM4Sand> make_pm4(const double dr = .5) {
        auto material = std::make_unique<PM4Sand>(1u, 12., .3, dr, .5, 100., .8, .5, .5, .1, 1.05, 1., 100., 32., .01, .5);

        material->initialize_base(nullptr);
        material->initialize(nullptr);
        material->set_initialized(true);

        return material;
    }

    unique_ptr<PM4Sand> make_confined() {
        auto material = make_pm4();
        for(auto I = 0u; I < 200u; ++I) {
            REQUIRE(SUANPAN_SUCCESS == material->update_incre_status(vec{-1.5E-5, -1.5E-5, 0., 0., 0., 0.}));
            material->commit_status();
        }
        return material;
    }
} // namespace

TEST_CASE("PM4Sand Material Properties", "[Material][Material.PM4Sand]") {
    const auto material = make_pm4();

    REQUIRE(material->get(PM4Sand::Parameter::POISSON) == Approx(.3));
    REQUIRE(material->get(PM4Sand::Parameter::PEAKSTRAIN) == Approx(0.));
    REQUIRE(material->get(PM4Sand::Parameter::CRACKSTRAIN) == Approx(0.));

    REQUIRE(material->get_initial_history().n_elem == 21);

    const auto copy = material->unique_copy();
    REQUIRE(copy != nullptr);
    REQUIRE(copy->get_initial_history().n_elem == 21);

    REQUIRE_NOTHROW(material->print());
}

TEST_CASE("PM4Sand Zero Increment", "[Material][Material.PM4Sand]") { suanpan::test::require_zero_increment(make_confined()); }

TEST_CASE("PM4Sand Small Strain Response", "[Material][Material.PM4Sand]") {
    SECTION("Elastic Compression") {
        const auto material = make_pm4();

        REQUIRE(SUANPAN_SUCCESS == material->update_trial_status(vec{-1E-6, -1E-6, -1E-6, 0., 0., 0.}));

        REQUIRE(material->get_trial_stress().is_finite());
        REQUIRE(material->get_trial_stiffness().is_finite());
        REQUIRE(suanpan::tensor::mean<3>(material->get_trial_stress()) < 0.);
    }
}

TEST_CASE("PM4Sand Consistent Tangent", "[Material][Material.PM4Sand]") {
    using suanpan::test::require_consistent_tangent;

    SECTION("Compression") { require_consistent_tangent(make_confined, vec{-1.5E-3, -1.5E-3, -1.5E-3, 0., 0., 0.}, 1E-3); }
    SECTION("Compression And Shear") { require_consistent_tangent(make_confined, vec{-1E-3, -3E-4, -3E-4, 0., 2E-3, 0.}, 1E-3); }
}

TEST_CASE("PM4Sand Drained Shearing", "[Material][Material.PM4Sand]") {
    const auto material = make_confined();

    for(auto I = 0u; I < 100u; ++I) {
        REQUIRE(SUANPAN_SUCCESS == material->update_incre_status(vec{2E-5, -1E-5, -1E-5, 0., 0., 0.}));
        material->commit_status();
    }

    REQUIRE(material->get_trial_stress().is_finite());
    REQUIRE(material->get_trial_stiffness().is_finite());
}
