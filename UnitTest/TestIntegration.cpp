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
#include <cmath>

template<typename F> static double test_integration(const IntegrationPlan& plan, F&& func) {
    double result = 0.;
    for(auto J = 0u; J < plan.n_rows; ++J) result += func(plan(J, 0)) * plan.weight(J);
    return result;
}

template<typename F> static double test_integration_2d(const IntegrationPlan& plan, F&& func) {
    double result = 0.;
    for(auto J = 0u; J < plan.n_rows; ++J) result += func(plan(J, 0), plan(J, 1)) * plan.weight(J);
    return result;
}

template<typename F> static double test_integration_3d(const IntegrationPlan& plan, F&& func) {
    double result = 0.;
    for(auto J = 0u; J < plan.n_rows; ++J) result += func(plan(J, 0), plan(J, 1), plan(J, 2)) * plan.weight(J);
    return result;
}

static double test_moment(const IntegrationPlan& plan, const unsigned order) {
    return test_integration(plan, [order](const double x) { return std::pow(x, static_cast<double>(order)); });
}

static double test_triangle_monomial(const IntegrationPlan& plan, const unsigned a, const unsigned b, const unsigned c) {
    double result = 0.;
    for(auto I = 0u; I < plan.n_rows; ++I) result += std::pow(plan(I, 0), static_cast<double>(a)) * std::pow(plan(I, 1), static_cast<double>(b)) * std::pow(plan(I, 2), static_cast<double>(c)) * plan.weight(I);
    return result;
}

static double test_triangle_moment(const unsigned a, const unsigned b, const unsigned c) {
    return 2. * std::tgamma(static_cast<double>(a) + 1.) * std::tgamma(static_cast<double>(b) + 1.) * std::tgamma(static_cast<double>(c) + 1.) / std::tgamma(static_cast<double>(a + b + c) + 3.);
}

static void test_plan_layout(const IntegrationPlan& plan, const unsigned rows, const unsigned cols) {
    REQUIRE(plan.n_rows == rows);
    REQUIRE(plan.n_cols == cols);
    REQUIRE(plan.get_data().n_rows == rows);
    REQUIRE(plan.get_data().n_cols == cols);
    for(auto I = 0u; I < rows; ++I) {
        const auto coordinate = plan.coor(I);
        REQUIRE(coordinate.n_elem == cols - 1);
        for(auto J = 0u; J < cols; ++J) REQUIRE(plan(I, J) == plan.get_data()(I, J));
        for(auto J = 0u; J + 1 < cols; ++J) REQUIRE(coordinate(J) == plan(I, J));
        REQUIRE(plan.weight(I) == plan(I, cols - 1));
    }
}

static void test_positive_weights(const IntegrationPlan& plan) {
    for(auto I = 0u; I < plan.n_rows; ++I) REQUIRE(plan.weight(I) > 0.);
}

static void test_symmetric_plan(const IntegrationPlan& plan) {
    for(auto I = 0u; I < plan.n_rows; ++I) {
        const auto J = plan.n_rows - 1 - I;
        REQUIRE(Approx(-plan(J, 0)).margin(1E-15).epsilon(1E-15) == plan(I, 0));
        REQUIRE(Approx(plan(J, plan.n_cols - 1)).margin(1E-15).epsilon(1E-15) == plan(I, plan.n_cols - 1));
    }
}

static void test_same_plan(const IntegrationPlan& lhs, const IntegrationPlan& rhs) {
    REQUIRE(lhs.n_rows == rhs.n_rows);
    REQUIRE(lhs.n_cols == rhs.n_cols);
    for(auto I = 0u; I < lhs.n_rows; ++I)
        for(auto J = 0u; J < lhs.n_cols; ++J) REQUIRE(lhs(I, J) == rhs(I, J));
}

static void test_tensor_product(const IntegrationPlan& plan, const unsigned dimension, const unsigned order, const double expected_sum) {
    auto rows = 1u;
    for(auto I = 0u; I < dimension; ++I) rows *= order;
    test_plan_layout(plan, rows, dimension + 1);

    double sum = 0.;
    for(auto I = 0u; I < plan.n_rows; ++I) sum += plan.weight(I);
    REQUIRE(sum == Approx(expected_sum).margin(1E-15).epsilon(1E-15));
    test_positive_weights(plan);
}

static double test_cubic(const double x) { return x * x * x + 2.; }

static double test_quartic(const double x) { return x * x * x * x - 2. * x * x * x - 6. * x * x + 2. * x - 1.; }

TEST_CASE("Integration Plan Data Access", "[Utility][Utility.Integration]") {
    const IntegrationPlan constant(1, 1, IntegrationPlan::Type::GAUSS);
    test_plan_layout(constant, 1, 2);
    REQUIRE(Approx(constant(0, 0)).margin(1E-15).epsilon(1E-15) == 0.);
    REQUIRE(Approx(constant.weight(0)).margin(1E-15).epsilon(1E-15) == 2.);
    REQUIRE(Approx(constant.coor(0)(0)).margin(1E-15).epsilon(1E-15) == 0.);

    const IntegrationPlan quad(2, 2, IntegrationPlan::Type::GAUSS);
    test_plan_layout(quad, 4, 3);
    const IntegrationPlan brick(3, 2, IntegrationPlan::Type::GAUSS);
    test_plan_layout(brick, 8, 4);

    const IntegrationPlan triangle(2, 3, IntegrationPlan::Type::TRIANGLE);
    test_plan_layout(triangle, 4, 4);
}

TEST_CASE("Radau Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 2u; I <= 10u; ++I) {
        const IntegrationPlan plan(1, I, IntegrationPlan::Type::RADAU);
        test_plan_layout(plan, I, 2);
        test_positive_weights(plan);
        REQUIRE(Approx(test_moment(plan, 0)).margin(1E-15).epsilon(1E-15) == 2.);
        REQUIRE(Approx(test_moment(plan, 1)).margin(1E-15).epsilon(1E-15) == 0.);
        REQUIRE(Approx(test_moment(plan, 2)).margin(1E-15).epsilon(1E-15) == 2. / 3.);

        auto has_left_endpoint = false;
        for(auto J = 0u; J < plan.n_rows; ++J) {
            REQUIRE(plan(J, 0) >= -1. - 1E-12);
            REQUIRE(plan(J, 0) <= 1. + 1E-12);
            if(std::abs(plan(J, 0) + 1.) < 1E-12) has_left_endpoint = true;
        }
        REQUIRE(has_left_endpoint);
    }
    for(auto I = 3u; I <= 10u; ++I) {
        const IntegrationPlan plan(1, I, IntegrationPlan::Type::RADAU);
        REQUIRE(Approx(test_integration(plan, test_cubic)).margin(1E-15).epsilon(1E-15) == 4);
        REQUIRE(Approx(test_moment(plan, 4)).margin(1E-15).epsilon(1E-15) == 2. / 5.);
    }
    for(auto I = 4u; I <= 10u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::RADAU), test_quartic)).margin(1E-15).epsilon(1E-15) == -5.6);
    for(auto I = 5u; I <= 10u; ++I) REQUIRE(Approx(test_moment(IntegrationPlan(1, I, IntegrationPlan::Type::RADAU), 6)).margin(1E-15).epsilon(1E-15) == 2. / 7.);
    for(auto I = 6u; I <= 10u; ++I) REQUIRE(Approx(test_moment(IntegrationPlan(1, I, IntegrationPlan::Type::RADAU), 8)).margin(1E-15).epsilon(1E-15) == 2. / 9.);
}

TEST_CASE("Lobatto Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 3u; I <= 20u; ++I) {
        const IntegrationPlan plan(1, I, IntegrationPlan::Type::LOBATTO);
        test_plan_layout(plan, I, 2);
        test_positive_weights(plan);
        test_symmetric_plan(plan);
        REQUIRE(Approx(test_moment(plan, 0)).margin(1E-15).epsilon(1E-15) == 2.);
        REQUIRE(Approx(test_moment(plan, 1)).margin(1E-15).epsilon(1E-15) == 0.);
        REQUIRE(Approx(test_moment(plan, 2)).margin(1E-15).epsilon(1E-15) == 2. / 3.);

        auto has_left_endpoint = false;
        auto has_right_endpoint = false;
        for(auto J = 0u; J < plan.n_rows; ++J) {
            REQUIRE(plan(J, 0) >= -1. - 1E-12);
            REQUIRE(plan(J, 0) <= 1. + 1E-12);
            if(std::abs(plan(J, 0) + 1.) < 1E-12) has_left_endpoint = true;
            if(std::abs(plan(J, 0) - 1.) < 1E-12) has_right_endpoint = true;
        }
        REQUIRE(has_left_endpoint);
        REQUIRE(has_right_endpoint);
        REQUIRE(Approx(test_integration(plan, test_cubic)).margin(1E-15).epsilon(1E-15) == 4);
    }
    for(auto I = 4u; I <= 20u; ++I) {
        const IntegrationPlan plan(1, I, IntegrationPlan::Type::LOBATTO);
        REQUIRE(Approx(test_integration(plan, test_quartic)).margin(1E-15).epsilon(1E-15) == -5.6);
        REQUIRE(Approx(test_moment(plan, 4)).margin(1E-15).epsilon(1E-15) == 2. / 5.);
    }
    for(auto I = 5u; I <= 20u; ++I) REQUIRE(Approx(test_moment(IntegrationPlan(1, I, IntegrationPlan::Type::LOBATTO), 6)).margin(1E-15).epsilon(1E-15) == 2. / 7.);
    for(auto I = 6u; I <= 20u; ++I) REQUIRE(Approx(test_moment(IntegrationPlan(1, I, IntegrationPlan::Type::LOBATTO), 8)).margin(1E-15).epsilon(1E-15) == 2. / 9.);
}

TEST_CASE("Gauss Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 1u; I <= 20u; ++I) {
        const IntegrationPlan plan(1, I, IntegrationPlan::Type::GAUSS);
        test_plan_layout(plan, I, 2);
        test_positive_weights(plan);
        test_symmetric_plan(plan);
        REQUIRE(Approx(test_moment(plan, 0)).margin(1E-15).epsilon(1E-15) == 2.);
        REQUIRE(Approx(test_moment(plan, 1)).margin(1E-15).epsilon(1E-15) == 0.);
        if(I >= 2) REQUIRE(Approx(test_moment(plan, 2)).margin(1E-15).epsilon(1E-15) == 2. / 3.);
        if(I >= 3) REQUIRE(Approx(test_moment(plan, 4)).margin(1E-15).epsilon(1E-15) == 2. / 5.);
        if(I >= 4) REQUIRE(Approx(test_moment(plan, 6)).margin(1E-15).epsilon(1E-15) == 2. / 7.);
        if(I >= 5) REQUIRE(Approx(test_moment(plan, 8)).margin(1E-15).epsilon(1E-15) == 2. / 9.);
        for(auto J = 0u; J < plan.n_rows; ++J) {
            REQUIRE(plan(J, 0) >= -1. - 1E-12);
            REQUIRE(plan(J, 0) <= 1. + 1E-12);
        }
    }
    for(auto I = 2u; I <= 20u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::GAUSS), test_cubic)).margin(1E-15).epsilon(1E-15) == 4);
    for(auto I = 3u; I <= 20u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::GAUSS), test_quartic)).margin(1E-15).epsilon(1E-15) == -5.6);
}

TEST_CASE("Chebyshev Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 2u; I <= 7u; ++I) {
        const IntegrationPlan plan(1, I, IntegrationPlan::Type::CHEBYSHEV);
        test_plan_layout(plan, I, 2);
        test_positive_weights(plan);
        test_symmetric_plan(plan);
        for(auto J = 0u; J < plan.n_rows; ++J) {
            REQUIRE(Approx(plan.weight(J)).margin(1E-15).epsilon(1E-15) == 2. / static_cast<double>(I));
            REQUIRE(plan(J, 0) >= -1. - 1E-12);
            REQUIRE(plan(J, 0) <= 1. + 1E-12);
        }
        REQUIRE(Approx(test_moment(plan, 0)).margin(1E-15).epsilon(1E-15) == 2.);
        REQUIRE(Approx(test_moment(plan, 1)).margin(1E-15).epsilon(1E-15) == 0.);
        REQUIRE(Approx(test_moment(plan, 2)).margin(1E-15).epsilon(1E-15) == 2. / 3.);
        REQUIRE(Approx(test_integration(plan, test_cubic)).margin(1E-15).epsilon(1E-15) == 4);
        if(I >= 4) REQUIRE(Approx(test_moment(plan, 4)).margin(1E-15).epsilon(1E-15) == 2. / 5.);
        if(I >= 6) REQUIRE(Approx(test_moment(plan, 6)).margin(1E-15).epsilon(1E-15) == 2. / 7.);
    }
    for(auto I = 4u; I <= 7u; ++I)
        REQUIRE(Approx(test_integration(IntegrationPlan(1, I, IntegrationPlan::Type::CHEBYSHEV), test_quartic)).margin(1E-15).epsilon(1E-15) == -5.6);
}

static double test_weighted_function(const double x) { return x * x + 2.; }

TEST_CASE("Hermite Integration Plan", "[Utility][Utility.Integration]") {
    const auto sqrt_pi = std::sqrt(std::acos(-1.));
    for(auto I = 2u; I <= 20u; ++I) {
        const IntegrationPlan plan(1, I, IntegrationPlan::Type::HERMITE);
        test_plan_layout(plan, I, 2);
        test_positive_weights(plan);
        test_symmetric_plan(plan);
        REQUIRE(Approx(test_moment(plan, 0)).margin(1E-15).epsilon(1E-15) == sqrt_pi);
        REQUIRE(Approx(test_moment(plan, 1)).margin(1E-15).epsilon(1E-15) == 0.);
        REQUIRE(Approx(test_moment(plan, 2)).margin(1E-15).epsilon(1E-15) == .5 * sqrt_pi);
        if(I >= 3) REQUIRE(Approx(test_moment(plan, 4)).margin(1E-15).epsilon(1E-15) == .75 * sqrt_pi);
        if(I >= 4) REQUIRE(Approx(test_moment(plan, 6)).margin(1E-15).epsilon(1E-15) == 1.875 * sqrt_pi);
        if(I >= 5) REQUIRE(Approx(test_moment(plan, 8)).margin(1E-15).epsilon(1E-15) == 6.5625 * sqrt_pi);
        REQUIRE(Approx(test_integration(plan, test_weighted_function)).margin(1E-15).epsilon(1E-15) == 4.431134627263787);
    }
}

TEST_CASE("Laguerre Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 2u; I <= 20u; ++I) {
        const IntegrationPlan plan(1, I, IntegrationPlan::Type::LAGUERRE);
        test_plan_layout(plan, I, 2);
        test_positive_weights(plan);
        for(auto J = 0u; J < plan.n_rows; ++J) REQUIRE(plan(J, 0) > 0.);
        REQUIRE(Approx(test_moment(plan, 0)).margin(1E-15).epsilon(1E-15) == 1.);
        REQUIRE(Approx(test_moment(plan, 1)).margin(1E-15).epsilon(1E-15) == 1.);
        REQUIRE(Approx(test_moment(plan, 2)).margin(1E-15).epsilon(1E-15) == 2.);
        REQUIRE(Approx(test_moment(plan, 3)).margin(1E-15).epsilon(1E-15) == 6.);
        if(I >= 3) REQUIRE(Approx(test_moment(plan, 4)).margin(1E-15).epsilon(1E-15) == 24.);
        if(I >= 4) REQUIRE(Approx(test_moment(plan, 6)).margin(1E-15).epsilon(1E-15) == 720.);
        if(I >= 5) REQUIRE(Approx(test_moment(plan, 8)).margin(1E-15).epsilon(1E-15) == 40320.);
        REQUIRE(Approx(test_integration(plan, test_weighted_function)).margin(1E-15).epsilon(1E-15) == 4.);
    }
}

TEST_CASE("Irons Integration Plan", "[Utility][Utility.Integration]") {
    SECTION("2D five-point rule") {
        const IntegrationPlan plan(2, 2, IntegrationPlan::Type::IRONS);
        test_plan_layout(plan, 5, 3);
        test_positive_weights(plan);
        for(auto J = 0u; J < plan.n_rows; ++J) {
            REQUIRE(plan(J, 0) >= -1. - 1E-12);
            REQUIRE(plan(J, 0) <= 1. + 1E-12);
            REQUIRE(plan(J, 1) >= -1. - 1E-12);
            REQUIRE(plan(J, 1) <= 1. + 1E-12);
        }
        REQUIRE(Approx(test_integration_2d(plan, [](double, double) { return 1.; })).margin(1E-15).epsilon(1E-15) == 4.);
        REQUIRE(Approx(test_integration_2d(plan, [](double x, double) { return x; })).margin(1E-15).epsilon(1E-15) == 0.);
        REQUIRE(Approx(test_integration_2d(plan, [](double, double y) { return y; })).margin(1E-15).epsilon(1E-15) == 0.);
        REQUIRE(Approx(test_integration_2d(plan, [](double x, double) { return x * x; })).margin(1E-15).epsilon(1E-15) == 4. / 3.);
        REQUIRE(Approx(test_integration_2d(plan, [](double, double y) { return y * y; })).margin(1E-15).epsilon(1E-15) == 4. / 3.);
        REQUIRE(Approx(test_integration_2d(plan, [](double x, double y) { return x * y; })).margin(1E-15).epsilon(1E-15) == 0.);
        REQUIRE(Approx(test_integration_2d(plan, [](double x, double) { return x * x * x; })).margin(1E-15).epsilon(1E-15) == 0.);
    }
    SECTION("3D six-point rule") {
        const IntegrationPlan plan(3, 2, IntegrationPlan::Type::IRONS);
        test_plan_layout(plan, 6, 4);
        test_positive_weights(plan);
        for(auto J = 0u; J < plan.n_rows; ++J) {
            REQUIRE(plan(J, 0) >= -1. - 1E-12);
            REQUIRE(plan(J, 0) <= 1. + 1E-12);
            REQUIRE(plan(J, 1) >= -1. - 1E-12);
            REQUIRE(plan(J, 1) <= 1. + 1E-12);
            REQUIRE(plan(J, 2) >= -1. - 1E-12);
            REQUIRE(plan(J, 2) <= 1. + 1E-12);
        }
        REQUIRE(Approx(test_integration_3d(plan, [](double, double, double) { return 1.; })).margin(1E-15).epsilon(1E-15) == 8.);
        REQUIRE(Approx(test_integration_3d(plan, [](double x, double, double) { return x; })).margin(1E-15).epsilon(1E-15) == 0.);
        REQUIRE(Approx(test_integration_3d(plan, [](double x, double y, double z) { return x * x + y * y + z * z; })).margin(1E-15).epsilon(1E-15) == 8.);
        REQUIRE(Approx(test_integration_3d(plan, [](double x, double y, double) { return x * y; })).margin(1E-15).epsilon(1E-15) == 0.);
    }
    SECTION("3D fourteen-point rule") {
        const IntegrationPlan plan(3, 3, IntegrationPlan::Type::IRONS);
        test_plan_layout(plan, 14, 4);
        test_positive_weights(plan);
        for(auto J = 0u; J < plan.n_rows; ++J) {
            REQUIRE(plan(J, 0) >= -1. - 1E-12);
            REQUIRE(plan(J, 0) <= 1. + 1E-12);
            REQUIRE(plan(J, 1) >= -1. - 1E-12);
            REQUIRE(plan(J, 1) <= 1. + 1E-12);
            REQUIRE(plan(J, 2) >= -1. - 1E-12);
            REQUIRE(plan(J, 2) <= 1. + 1E-12);
        }
        REQUIRE(Approx(test_integration_3d(plan, [](double, double, double) { return 1.; })).margin(1E-15).epsilon(1E-15) == 8.);
        REQUIRE(Approx(test_integration_3d(plan, [](double x, double y, double z) { return x * x + y * y + z * z; })).margin(1E-15).epsilon(1E-15) == 8.);
        REQUIRE(Approx(test_integration_3d(plan, [](double x, double y, double z) { return x * x * x * x + y * y * y * y + z * z * z * z; })).margin(1E-15).epsilon(1E-15) == 24. / 5.);
        REQUIRE(Approx(test_integration_3d(plan, [](double x, double y, double z) { return x * x * y * y + x * x * z * z + y * y * z * z; })).margin(1E-15).epsilon(1E-15) == 8. / 3.);
        REQUIRE(Approx(test_integration_3d(plan, [](double x, double y, double z) { return x * y * z; })).margin(1E-15).epsilon(1E-15) == 0.);
    }
}

TEST_CASE("Triangle Integration Plan", "[Utility][Utility.Integration]") {
    for(auto I = 1u; I <= 5u; ++I) {
        const IntegrationPlan plan(2, I, IntegrationPlan::Type::TRIANGLE);
        const auto rows = I == 1u ? 1u : I == 2u ? 3u :
                                     I == 3u     ? 4u :
                                     I == 4u     ? 6u :
                                                   7u;
        test_plan_layout(plan, rows, 4);

        for(auto J = 0u; J < plan.n_rows; ++J) {
            const auto sum = plan(J, 0) + plan(J, 1) + plan(J, 2);
            REQUIRE(Approx(sum).margin(1E-15).epsilon(1E-15) == 1.);
            REQUIRE(plan(J, 0) >= -1E-12);
            REQUIRE(plan(J, 1) >= -1E-12);
            REQUIRE(plan(J, 2) >= -1E-12);
            REQUIRE(plan(J, 0) <= 1. + 1E-12);
            REQUIRE(plan(J, 1) <= 1. + 1E-12);
            REQUIRE(plan(J, 2) <= 1. + 1E-12);
        }

        for(auto A = 0u; A <= I; ++A)
            for(auto B = 0u; A + B <= I; ++B)
                for(auto C = 0u; A + B + C <= I; ++C) REQUIRE(Approx(test_triangle_monomial(plan, A, B, C)).margin(1E-15).epsilon(1E-15) == test_triangle_moment(A, B, C));
    }
}

TEST_CASE("Tensor Product Integration Plans", "[Utility][Utility.Integration]") {
    SECTION("Gauss") {
        test_tensor_product(IntegrationPlan(2, 3, IntegrationPlan::Type::GAUSS), 2, 3, 4.);
        test_tensor_product(IntegrationPlan(3, 2, IntegrationPlan::Type::GAUSS), 3, 2, 8.);

        const IntegrationPlan quad(2, 3, IntegrationPlan::Type::GAUSS);
        REQUIRE(Approx(test_integration_2d(quad, [](double x, double y) { return x * x * y * y * y * y; })).margin(1E-15).epsilon(1E-15) == 4. / 15.);
        const IntegrationPlan brick(3, 2, IntegrationPlan::Type::GAUSS);
        REQUIRE(Approx(test_integration_3d(brick, [](double x, double y, double z) { return x * x + y * y + z * z + 1.; })).margin(1E-15).epsilon(1E-15) == 16.);
    }
    SECTION("Lobatto") {
        test_tensor_product(IntegrationPlan(2, 4, IntegrationPlan::Type::LOBATTO), 2, 4, 4.);
        test_tensor_product(IntegrationPlan(3, 3, IntegrationPlan::Type::LOBATTO), 3, 3, 8.);

        const IntegrationPlan quad(2, 4, IntegrationPlan::Type::LOBATTO);
        REQUIRE(Approx(test_integration_2d(quad, [](double x, double y) { return (x * x + 1.) * (y * y + 1.); })).margin(1E-15).epsilon(1E-15) == 64. / 9.);
        const IntegrationPlan brick(3, 3, IntegrationPlan::Type::LOBATTO);
        REQUIRE(Approx(test_integration_3d(brick, [](double x, double y, double z) { return x * x + y * y + z * z + 1.; })).margin(1E-15).epsilon(1E-15) == 16.);
    }
    SECTION("Radau") {
        test_tensor_product(IntegrationPlan(2, 4, IntegrationPlan::Type::RADAU), 2, 4, 4.);
        test_tensor_product(IntegrationPlan(3, 3, IntegrationPlan::Type::RADAU), 3, 3, 8.);

        const IntegrationPlan quad(2, 4, IntegrationPlan::Type::RADAU);
        REQUIRE(Approx(test_integration_2d(quad, [](double x, double y) { return (x * x + 1.) * (y * y + 1.); })).margin(1E-15).epsilon(1E-15) == 64. / 9.);
        const IntegrationPlan brick(3, 3, IntegrationPlan::Type::RADAU);
        REQUIRE(Approx(test_integration_3d(brick, [](double x, double y, double z) { return x * x + y * y + z * z + 1.; })).margin(1E-15).epsilon(1E-15) == 16.);
    }
    SECTION("Chebyshev") {
        test_tensor_product(IntegrationPlan(2, 4, IntegrationPlan::Type::CHEBYSHEV), 2, 4, 4.);
        test_tensor_product(IntegrationPlan(3, 4, IntegrationPlan::Type::CHEBYSHEV), 3, 4, 8.);

        const IntegrationPlan quad(2, 4, IntegrationPlan::Type::CHEBYSHEV);
        REQUIRE(Approx(test_integration_2d(quad, [](double x, double y) { return (x * x + 1.) * (y * y + 1.); })).margin(1E-15).epsilon(1E-15) == 64. / 9.);
        const IntegrationPlan brick(3, 4, IntegrationPlan::Type::CHEBYSHEV);
        REQUIRE(Approx(test_integration_3d(brick, [](double x, double y, double z) { return x * x + y * y + z * z + 1.; })).margin(1E-15).epsilon(1E-15) == 16.);
    }
    SECTION("Hermite") {
        const auto pi = std::acos(-1.);
        const auto sqrt_pi = std::sqrt(pi);
        test_tensor_product(IntegrationPlan(2, 3, IntegrationPlan::Type::HERMITE), 2, 3, pi);
        test_tensor_product(IntegrationPlan(3, 3, IntegrationPlan::Type::HERMITE), 3, 3, pi * sqrt_pi);

        const IntegrationPlan quad(2, 3, IntegrationPlan::Type::HERMITE);
        REQUIRE(Approx(test_integration_2d(quad, [](double x, double y) { return (x * x + 1.) * (y * y + 1.); })).margin(1E-15).epsilon(1E-15) == 2.25 * pi);
        const IntegrationPlan brick(3, 3, IntegrationPlan::Type::HERMITE);
        REQUIRE(Approx(test_integration_3d(brick, [](double x, double y, double z) { return (x * x + 1.) * (y * y + 1.) * (z * z + 1.); })).margin(1E-15).epsilon(1E-15) == 3.375 * pi * sqrt_pi);
    }
    SECTION("Laguerre") {
        test_tensor_product(IntegrationPlan(2, 3, IntegrationPlan::Type::LAGUERRE), 2, 3, 1.);
        test_tensor_product(IntegrationPlan(3, 3, IntegrationPlan::Type::LAGUERRE), 3, 3, 1.);

        const IntegrationPlan quad(2, 3, IntegrationPlan::Type::LAGUERRE);
        REQUIRE(Approx(test_integration_2d(quad, [](double x, double y) { return (x * x + 1.) * (y * y + 1.); })).margin(1E-15).epsilon(1E-15) == 9.);
        const IntegrationPlan brick(3, 3, IntegrationPlan::Type::LAGUERRE);
        REQUIRE(Approx(test_integration_3d(brick, [](double x, double y, double z) { return (x * x + 1.) * (y * y + 1.) * (z * z + 1.); })).margin(1E-15).epsilon(1E-15) == 27.);
    }
}

TEST_CASE("Integration Plan Order Clamping", "[Utility][Utility.Integration]") {
    test_same_plan(IntegrationPlan(1, 0, IntegrationPlan::Type::GAUSS), IntegrationPlan(1, 1, IntegrationPlan::Type::GAUSS));
    test_same_plan(IntegrationPlan(1, 21, IntegrationPlan::Type::GAUSS), IntegrationPlan(1, 20, IntegrationPlan::Type::GAUSS));
    test_same_plan(IntegrationPlan(1, 100, IntegrationPlan::Type::GAUSS), IntegrationPlan(1, 20, IntegrationPlan::Type::GAUSS));

    test_same_plan(IntegrationPlan(1, 0, IntegrationPlan::Type::HERMITE), IntegrationPlan(1, 2, IntegrationPlan::Type::HERMITE));
    test_same_plan(IntegrationPlan(1, 1, IntegrationPlan::Type::HERMITE), IntegrationPlan(1, 2, IntegrationPlan::Type::HERMITE));
    test_same_plan(IntegrationPlan(1, 21, IntegrationPlan::Type::HERMITE), IntegrationPlan(1, 20, IntegrationPlan::Type::HERMITE));

    test_same_plan(IntegrationPlan(1, 0, IntegrationPlan::Type::CHEBYSHEV), IntegrationPlan(1, 2, IntegrationPlan::Type::CHEBYSHEV));
    test_same_plan(IntegrationPlan(1, 1, IntegrationPlan::Type::CHEBYSHEV), IntegrationPlan(1, 2, IntegrationPlan::Type::CHEBYSHEV));

    test_same_plan(IntegrationPlan(1, 0, IntegrationPlan::Type::LOBATTO), IntegrationPlan(1, 3, IntegrationPlan::Type::LOBATTO));
    test_same_plan(IntegrationPlan(1, 2, IntegrationPlan::Type::LOBATTO), IntegrationPlan(1, 3, IntegrationPlan::Type::LOBATTO));
    test_same_plan(IntegrationPlan(1, 21, IntegrationPlan::Type::LOBATTO), IntegrationPlan(1, 20, IntegrationPlan::Type::LOBATTO));

    test_same_plan(IntegrationPlan(1, 0, IntegrationPlan::Type::RADAU), IntegrationPlan(1, 2, IntegrationPlan::Type::RADAU));
    test_same_plan(IntegrationPlan(1, 1, IntegrationPlan::Type::RADAU), IntegrationPlan(1, 2, IntegrationPlan::Type::RADAU));
    test_same_plan(IntegrationPlan(1, 11, IntegrationPlan::Type::RADAU), IntegrationPlan(1, 10, IntegrationPlan::Type::RADAU));
    test_same_plan(IntegrationPlan(1, 100, IntegrationPlan::Type::RADAU), IntegrationPlan(1, 10, IntegrationPlan::Type::RADAU));

    test_same_plan(IntegrationPlan(1, 0, IntegrationPlan::Type::LAGUERRE), IntegrationPlan(1, 2, IntegrationPlan::Type::LAGUERRE));
    test_same_plan(IntegrationPlan(1, 1, IntegrationPlan::Type::LAGUERRE), IntegrationPlan(1, 2, IntegrationPlan::Type::LAGUERRE));
    test_same_plan(IntegrationPlan(1, 21, IntegrationPlan::Type::LAGUERRE), IntegrationPlan(1, 20, IntegrationPlan::Type::LAGUERRE));
}

TEST_CASE("Invalid Integration Plans", "[Utility][Utility.Integration]") {
    REQUIRE_THROWS_AS(IntegrationPlan(0, 2, IntegrationPlan::Type::GAUSS), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(4, 2, IntegrationPlan::Type::GAUSS), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(0, 3, IntegrationPlan::Type::HERMITE), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(4, 3, IntegrationPlan::Type::HERMITE), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(0, 2, IntegrationPlan::Type::CHEBYSHEV), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(4, 2, IntegrationPlan::Type::CHEBYSHEV), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(0, 3, IntegrationPlan::Type::LOBATTO), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(4, 3, IntegrationPlan::Type::LOBATTO), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(0, 2, IntegrationPlan::Type::RADAU), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(4, 2, IntegrationPlan::Type::RADAU), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(0, 2, IntegrationPlan::Type::LAGUERRE), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(4, 2, IntegrationPlan::Type::LAGUERRE), std::invalid_argument);

    REQUIRE_THROWS_AS(IntegrationPlan(1, 2, IntegrationPlan::Type::IRONS), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(2, 1, IntegrationPlan::Type::IRONS), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(2, 3, IntegrationPlan::Type::IRONS), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(3, 1, IntegrationPlan::Type::IRONS), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(3, 4, IntegrationPlan::Type::IRONS), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(4, 2, IntegrationPlan::Type::IRONS), std::invalid_argument);

    REQUIRE_THROWS_AS(IntegrationPlan(3, 1, IntegrationPlan::Type::TRIANGLE), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(3, 5, IntegrationPlan::Type::TRIANGLE), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(2, 0, IntegrationPlan::Type::TRIANGLE), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(2, 6, IntegrationPlan::Type::TRIANGLE), std::invalid_argument);

    REQUIRE_THROWS_AS(IntegrationPlan(1, 8, IntegrationPlan::Type::CHEBYSHEV), std::invalid_argument);
    REQUIRE_THROWS_AS(IntegrationPlan(1, 20, IntegrationPlan::Type::CHEBYSHEV), std::invalid_argument);
}
