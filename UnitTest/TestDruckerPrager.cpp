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
/**
 * @file TestDruckerPrager.cpp
 * @brief Tests for the Drucker--Prager material family.
 *
 * @author tlc
 * @date 15/11/2026
 * @version 0.1.0
 * @addtogroup UnitTest
 * @{
 */

#include "MaterialTest.h"

#include <Material/Material3D/DruckerPrager/BilinearDP.h>
#include <Material/Material3D/DruckerPrager/ExpDP.h>
#include <Recorder/OutputType.h>
#include <Toolbox/tensor.h>

namespace tensor = suanpan::tensor;

namespace {
    constexpr double elastic_modulus = 1E4;
    constexpr double poissons_ratio = .3;
    constexpr double eta_yield = .355;
    constexpr double eta_flow = .355;
    constexpr double xi = .974;
    constexpr double cohesion = .5;
    constexpr double cohesion_slope = 100.;

    unique_ptr<BilinearDP> make_bilinear(const double flow = eta_flow) {
        auto material = std::make_unique<BilinearDP>(1u, elastic_modulus, poissons_ratio, eta_yield, flow, xi, cohesion, cohesion_slope);

        material->initialize_base(nullptr);
        material->initialize(nullptr);
        material->set_initialized(true);

        return material;
    }

    unique_ptr<ExpDP> make_exp() {
        auto material = std::make_unique<ExpDP>(1u, elastic_modulus, poissons_ratio, eta_yield, eta_flow, xi, cohesion, 2., 200.);

        material->initialize_base(nullptr);
        material->initialize(nullptr);
        material->set_initialized(true);

        return material;
    }

    double plastic_strain(const Material& material) { return material.record(OutputType::HIST).front()(0); }
} // namespace

TEST_CASE("BilinearDP Material Properties", "[Material][Material.DruckerPrager]") {
    const auto material = make_bilinear();

    REQUIRE(material->get(BilinearDP::Parameter::ELASTIC) == Approx(elastic_modulus));
    REQUIRE(material->get(BilinearDP::Parameter::POISSON) == Approx(poissons_ratio));
    REQUIRE(material->get(BilinearDP::Parameter::SHEAR) == Approx(elastic_modulus / 2.6));
    REQUIRE(material->get(BilinearDP::Parameter::BULK) == Approx(elastic_modulus / 1.2));
    REQUIRE(material->get(BilinearDP::Parameter::PEAKSTRAIN) == Approx(0.));
    REQUIRE(material->get(BilinearDP::Parameter::CRACKSTRAIN) == Approx(0.));

    REQUIRE(material->get_initial_history().n_elem == 1);

    const auto copy = material->unique_copy();
    REQUIRE(copy != nullptr);
    REQUIRE(copy->get(BilinearDP::Parameter::ELASTIC) == Approx(elastic_modulus));
    REQUIRE(copy->get_initial_history().n_elem == 1);

    REQUIRE_NOTHROW(material->print());
    REQUIRE_NOTHROW(copy->print());
    // the derived classes override print, call the base implementation directly
    REQUIRE_NOTHROW(material->NonlinearDruckerPrager::print());
}

TEST_CASE("BilinearDP Zero Increment", "[Material][Material.DruckerPrager]") {
    const auto material = make_bilinear();

    suanpan::test::require_zero_increment(material);
    REQUIRE(0. == Approx(plastic_strain(*material)));
}

TEST_CASE("BilinearDP Elastic Response", "[Material][Material.DruckerPrager]") {
    const auto material = make_bilinear();

    const vec strain{-1E-5, -1E-5, -1E-5, 0., 0., 0.};

    REQUIRE(SUANPAN_SUCCESS == material->update_trial_status(strain));
    REQUIRE(material->get_trial_stress().is_finite());
    REQUIRE(material->get_trial_stiffness().is_finite());
    REQUIRE(norm(material->get_trial_stress() - material->get_initial_stiffness() * strain) < 1E-10);
    REQUIRE(0. == Approx(plastic_strain(*material)));
}

TEST_CASE("BilinearDP Plastic Response", "[Material][Material.DruckerPrager]") {
    SECTION("Associated Flow") {
        const auto material = make_bilinear();

        REQUIRE(SUANPAN_SUCCESS == material->update_trial_status(vec{-1E-3, 0., 0., 0., 0., 0.}));

        REQUIRE(material->get_trial_stress().is_finite());
        REQUIRE(material->get_trial_stiffness().is_finite());
        material->commit_status();
        REQUIRE(plastic_strain(*material) > 0.);

        const auto previous = plastic_strain(*material);

        for(auto I = 0u; I < 10u; ++I) {
            REQUIRE(SUANPAN_SUCCESS == material->update_incre_status(vec{-5E-4, 0., 0., 0., 0., 0.}));
            material->commit_status();
        }

        REQUIRE(material->get_trial_stress().is_finite());
        REQUIRE(material->get_trial_stiffness().is_finite());
        REQUIRE(plastic_strain(*material) > previous);
    }

    SECTION("Nonassociated Flow") {
        const auto material = make_bilinear(.2);

        REQUIRE(SUANPAN_SUCCESS == material->update_trial_status(vec{-1E-3, 0., 0., 0., 0., 0.}));

        REQUIRE(material->get_trial_stress().is_finite());
        REQUIRE(material->get_trial_stiffness().is_finite());
        material->commit_status();
        REQUIRE(plastic_strain(*material) > 0.);
    }

    SECTION("Exponential Hardening") {
        const auto material = make_exp();

        for(auto I = 0u; I < 10u; ++I) {
            REQUIRE(SUANPAN_SUCCESS == material->update_incre_status(vec{-2E-4, 0., 0., 0., 1E-4, 0.}));
            material->commit_status();
        }

        REQUIRE(material->get_trial_stress().is_finite());
        REQUIRE(material->get_trial_stiffness().is_finite());
        REQUIRE(plastic_strain(*material) > 0.);
    }
}

TEST_CASE("BilinearDP Consistent Tangent", "[Material][Material.DruckerPrager]") {
    using suanpan::test::require_consistent_tangent;

    const auto make_confined = [] {
        auto material = make_bilinear();
        for(auto I = 0u; I < 50u; ++I) {
            REQUIRE(SUANPAN_SUCCESS == material->update_incre_status(vec{-1E-4, -1E-4, -1E-4, 0., 0., 0.}));
            material->commit_status();
        }
        return material;
    };

    constexpr auto tolerance = 1E-3;

    SECTION("Compression") { require_consistent_tangent(make_confined, vec{-1E-3, 0., 0., 0., 0., 0.}, tolerance); }
    SECTION("Compression And Shear") { require_consistent_tangent(make_confined, vec{-1E-3, -3E-4, -3E-4, 0., 1E-3, 0.}, tolerance); }
    SECTION("Shear") { require_consistent_tangent(make_confined, vec{0., 0., 0., 0., 1E-3, 0.}, tolerance); }
}

TEST_CASE("ExpDP Material Properties", "[Material][Material.DruckerPrager]") {
    const auto material = make_exp();

    REQUIRE(material->get(ExpDP::Parameter::ELASTIC) == Approx(elastic_modulus));
    REQUIRE(material->get(ExpDP::Parameter::POISSON) == Approx(poissons_ratio));
    REQUIRE(material->get(ExpDP::Parameter::SHEAR) == Approx(elastic_modulus / 2.6));
    REQUIRE(material->get(ExpDP::Parameter::BULK) == Approx(elastic_modulus / 1.2));
    REQUIRE(material->get_initial_history().n_elem == 1);

    const auto copy = material->unique_copy();
    REQUIRE(copy != nullptr);
    REQUIRE(copy->get(ExpDP::Parameter::ELASTIC) == Approx(elastic_modulus));

    REQUIRE_NOTHROW(material->print());
    REQUIRE_NOTHROW(copy->print());
}

TEST_CASE("ExpDP Zero Increment", "[Material][Material.DruckerPrager]") {
    suanpan::test::require_zero_increment(make_exp());
}

TEST_CASE("BilinearDP Apex Return", "[Material][Material.DruckerPrager]") {
    SECTION("Associated Flow") {
        const auto material = make_bilinear();

        REQUIRE(SUANPAN_SUCCESS == material->update_trial_status(vec{1E-3, 1E-3, 1E-3, 0., 0., 0.}));

        REQUIRE(material->get_trial_stress().is_finite());
        REQUIRE(material->get_trial_stiffness().is_finite());
        REQUIRE(tensor::stress::norm(tensor::dev(material->get_trial_stress())) < 1E-10);
        material->commit_status();
        REQUIRE(plastic_strain(*material) > 0.);
    }

    SECTION("Nonassociated Flow") {
        const auto material = make_bilinear(.2);

        REQUIRE(SUANPAN_SUCCESS == material->update_trial_status(vec{1E-3, 1E-3, 1E-3, 0., 0., 0.}));

        REQUIRE(material->get_trial_stress().is_finite());
        REQUIRE(material->get_trial_stiffness().is_finite());
        REQUIRE(tensor::stress::norm(tensor::dev(material->get_trial_stress())) < 1E-10);
        material->commit_status();
        REQUIRE(plastic_strain(*material) > 0.);
    }
}
