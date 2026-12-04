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
 * @file TestHSBrick.cpp
 * @brief Tests for the HS-Brick small strain soil model.
 *
 * @author tlc
 * @date 03/12/2026
 * @version 0.1.0
 * @addtogroup UnitTest
 * @{
 */

#include "CatchHeader.h"

#include <Material/Material3D/Clay/HSBrick.h>
#include <Toolbox/tensor.h>

namespace {
    struct WarningSuppressor {
        const bool previous_print = SUANPAN_PRINT;
        const unsigned previous_warnings = SUANPAN_WARNING_COUNT;
        WarningSuppressor() { SUANPAN_PRINT = false; }
        ~WarningSuppressor() {
            SUANPAN_PRINT = previous_print;
            SUANPAN_WARNING_COUNT = previous_warnings;
        }
    };

    constexpr double e50 = 8500.;
    constexpr double eur = 25750.;
    constexpr double poisson = .29;
    constexpr double exponent = .7;
    constexpr double pref = 100.;
    constexpr double cohesion = 6.;
    constexpr double phi = 28.;
    constexpr double psi = 6.;
    constexpr double gamma07 = 3E-4;
    constexpr double g0 = 60000.;
    constexpr double rf = .9;
    // one-off calibration of the paper parameter set for Eoed_ref = 6150 kPa and K0_NC = .8
    constexpr double alpha = .52594;
    constexpr double hpp = 8541.8;

    unique_ptr<HSBrick> make_brick_with(const double a, const double h) {
        auto material = std::make_unique<HSBrick>(1u, e50, eur, poisson, exponent, pref, cohesion, phi, psi, gamma07, g0, rf, a, h);

        material->initialize_base(nullptr);
        material->initialize(nullptr);
        material->set_initialized(true);

        return material;
    }

    unique_ptr<HSBrick> make_brick() { return make_brick_with(alpha, hpp); }

    void apply_confined(HSBrick& material) {
        for(auto I = 0u; I < 300u; ++I) {
            REQUIRE(SUANPAN_SUCCESS == material.update_incre_status(vec{0., 0., -2.5E-5, 0., 0., 0.}));
            material.commit_status();
        }
    }

    unique_ptr<HSBrick> make_confined() {
        auto material = make_brick();
        apply_confined(*material);
        return material;
    }

    void require_consistent_tangent(const vec& increment, const double relative_tolerance) {
        const auto base = make_confined();
        const vec target = base->get_current_strain() + increment;

        REQUIRE(SUANPAN_SUCCESS == base->update_trial_status(target));

        const mat tangent = base->get_trial_stiffness();
        const vec stress = base->get_trial_stress();

        mat numerical(6, 6, fill::none);

        for(auto I = 0u; I < 6u; ++I) {
            const auto delta = 1E-6 * std::max(1., std::fabs(target(I)));
            auto perturbed = target;
            perturbed(I) += delta;

            auto other = base->unique_copy();
            REQUIRE(SUANPAN_SUCCESS == other->update_trial_status(perturbed));

            numerical.col(I) = (other->get_trial_stress() - stress) / delta;
        }

        REQUIRE(norm(tangent - numerical) < relative_tolerance * norm(tangent));
    }
} // namespace

TEST_CASE("HSBrick Material Properties", "[Material.HSBrick]") {
    const auto material = make_brick();

    REQUIRE(material->get(HSBrick::Parameter::ELASTIC) == Approx(2. * (1. + poisson) * g0));
    REQUIRE(material->get(HSBrick::Parameter::POISSON) == Approx(poisson));
    REQUIRE(material->get(HSBrick::Parameter::SHEAR) == Approx(g0));
    REQUIRE(material->get(HSBrick::Parameter::BULK) == Approx(g0 * 2. * (1. + poisson) / (3. - 6. * poisson)));

    REQUIRE(material->get_initial_history().n_elem == 3 + 6 * 10);
    REQUIRE(material->get_initial_history()(1) == Approx(pref));

    const auto copy = material->unique_copy();
    REQUIRE(copy != nullptr);
    REQUIRE(copy->get(HSBrick::Parameter::SHEAR) == Approx(g0));

    REQUIRE_NOTHROW(material->print());
}

TEST_CASE("HSBrick Small Strain Response", "[Material.HSBrick]") {
    SECTION("Elastic Compression") {
        const auto material = make_brick();

        REQUIRE(SUANPAN_SUCCESS == material->update_trial_status(vec{-1E-6, -1E-6, 0., 0., 0., 0.}));

        REQUIRE(material->get_trial_stress().is_finite());
        REQUIRE(material->get_trial_stiffness().is_finite());
        REQUIRE(tensor::mean<3>(material->get_trial_stress()) < 0.);
        REQUIRE(material->get_trial_stiffness()(0, 0) > 0.);
        REQUIRE(material->get_trial_stiffness()(0, 0) < 2. * (1. + poisson) * g0);
    }

    SECTION("Elastic Shear") {
        const auto material = make_brick();

        REQUIRE(SUANPAN_SUCCESS == material->update_trial_status(vec{-1E-7, 0., 0., 0., 1E-6, 0.}));

        REQUIRE(material->get_trial_stress().is_finite());
        REQUIRE(material->get_trial_stiffness().is_finite());
        REQUIRE(tensor::stress::norm(tensor::dev(material->get_trial_stress())) > 0.);
    }
}

TEST_CASE("HSBrick Confined Response", "[Material.HSBrick]") {
    const auto material = make_confined();

    REQUIRE(material->get_current_stress().is_finite());
    REQUIRE(material->get_current_stiffness().is_finite());
    REQUIRE(material->get_current_stress()(0) < 0.);
    REQUIRE(material->get_current_stress()(1) < 0.);

    const auto copy = material->unique_copy();
    REQUIRE(copy != nullptr);
}

TEST_CASE("HSBrick Cap Parameters", "[Material.HSBrick]") {
    const auto make_cap_active = [](const double a, const double h, const vec& increment) {
        auto material = make_brick_with(a, h);

        for(auto I = 0u; I < 300u; ++I) {
            REQUIRE(SUANPAN_SUCCESS == material->update_incre_status(increment));
            material->commit_status();
        }

        return material;
    };

    // both paths drive the pressure above pc0 so that the cap mechanism is active
    const vec isotropic{-1E-5, -1E-5, -1E-5, 0., 0., 0.};
    const vec isotropic_shear{-1E-5, -1E-5, -1E-5, 0., 2E-6, 0.};

    const auto reference = make_cap_active(alpha, hpp, isotropic);
    const auto stiffer_hardening = make_cap_active(alpha, 2. * hpp, isotropic);
    const auto narrower_cap = make_cap_active(.5 * alpha, hpp, isotropic_shear);
    const auto reference_shear = make_cap_active(alpha, hpp, isotropic_shear);

    REQUIRE(norm(reference->get_current_stress() - stiffer_hardening->get_current_stress()) > 1E-3 * norm(reference->get_current_stress()));
    REQUIRE(norm(reference_shear->get_current_stress() - narrower_cap->get_current_stress()) > 1E-3 * norm(reference_shear->get_current_stress()));
}

TEST_CASE("HSBrick Cap Parameter Signs", "[Material.HSBrick]") {
    const vec isotropic{-1E-5, -1E-5, -1E-5, 0., 0., 0.};

    const auto make_cap_active = [&](const double a, const double h) {
        auto material = make_brick_with(a, h);

        for(auto I = 0u; I < 300u; ++I) {
            REQUIRE(SUANPAN_SUCCESS == material->update_incre_status(isotropic));
            material->commit_status();
        }

        return material;
    };

    const auto reference = make_cap_active(alpha, hpp);

    unique_ptr<HSBrick> negated;
    {
        const WarningSuppressor suppressor;
        negated = make_cap_active(-alpha, -hpp);
    }

    REQUIRE(norm(reference->get_current_stress() - negated->get_current_stress()) < 1E-8 * norm(reference->get_current_stress()));
}

TEST_CASE("HSBrick Consistent Tangent", "[Material.HSBrick]") {
    SECTION("Compression") { require_consistent_tangent(vec{0., 0., -2.1E-4, 0., 0., 0.}, 1E-3); }
    SECTION("Compression And Shear") { require_consistent_tangent(vec{0., 0., -2.1E-4, 0., 1E-4, 0.}, 1E-3); }
    SECTION("Shear") { require_consistent_tangent(vec{0., 0., -5E-5, 0., 2E-4, 0.}, 1E-3); }
}
