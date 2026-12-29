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

#include <Toolbox/IntegrationPlan.h>

static double test_integration(const IntegrationPlan& plan, double (*func)(double)) {
    double result = 0.;
    for(auto J = 0u; J < plan.n_rows; ++J) result += func(plan(J, 0)) * plan.weight(J);
    return result;
}

static double test_cubic(const double x) { return x * x * x + 2.; }

static double test_quartic(const double x) { return x * x * x * x - 2. * x * x * x - 6. * x * x + 2. * x - 1.; }

TEST_CASE("Radau Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 3u; I <= 10u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::RADAU), test_cubic)) == 4);
    for(auto I = 4u; I <= 10u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::RADAU), test_quartic)) == -5.6);
}

TEST_CASE("Lobatto Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 3u; I <= 20u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::LOBATTO), test_cubic)) == 4);
    for(auto I = 4u; I <= 20u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::LOBATTO), test_quartic)) == -5.6);
}

TEST_CASE("Gauss Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 2u; I <= 20u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::GAUSS), test_cubic)) == 4);
    for(auto I = 3u; I <= 20u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::GAUSS), test_quartic)) == -5.6);
}

TEST_CASE("Chebyshev Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 2u; I <= 7u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::CHEBYSHEV), test_cubic)) == 4);
    for(auto I = 4u; I <= 7u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::CHEBYSHEV), test_quartic)) == -5.6);
}

static double test_weighted_function(const double x) { return x * x + 2.; }

TEST_CASE("Hermite Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 2u; I <= 20u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::HERMITE), test_weighted_function)) == 4.43113);
}

TEST_CASE("Laguerre Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 2u; I <= 20u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::LAGUERRE), test_weighted_function)) == 4);
}
