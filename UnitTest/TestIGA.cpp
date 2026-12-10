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
 * @file TestIGA.cpp
 * @brief Tests for isogeometric analysis utilities.
 *
 * @author tlc
 * @date 06/12/2026
 * @version 0.1.0
 * @addtogroup UnitTest
 * @{
 */

#include "CatchHeader.h"

#include <Element/Utility/IGA/NURBSSurface.h>
#include <Element/Utility/IGA/NURBSVolume.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
    constexpr double relative_epsilon = 1E-9;
    constexpr double absolute_margin = 1E-10;

    void check_span(const std::vector<uword>& expected, const uvec& actual, const std::string& label) {
        INFO(label);

        REQUIRE(expected.size() == actual.n_elem);

        for(uword I{0}; I < actual.n_elem; ++I) CHECK(expected[I] == actual(I));
    }

    void check_close(const vec& a, const vec& b, const double tolerance, const std::string& label) {
        INFO(label);

        REQUIRE(a.n_elem == b.n_elem);

        const auto scale = std::max({1., norm(a), norm(b)});
        CHECK(norm(a - b) <= tolerance * scale);
    }

    field<vec> make_curve_net(const uword size, const uword dimension, const double offset = 0.) {
        field<vec> net(size);

        for(uword I{0}; I < size; ++I) {
            net(I).set_size(dimension);
            for(uword J{0}; J < dimension; ++J) net(I)(J) = offset + .7 * static_cast<double>(I) + 1.3 * static_cast<double>(J) + std::sin(.3 * static_cast<double>(I + 2 * J));
        }

        return net;
    }

    field<vec> make_surface_net(const uword size_u, const uword size_v, const uword dimension, const double offset = 0.) {
        field<vec> net(size_u, size_v);

        for(uword I{0}; I < size_u; ++I)
            for(uword J{0}; J < size_v; ++J) {
                net(I, J).set_size(dimension);
                for(uword K{0}; K < dimension; ++K) net(I, J)(K) = offset + .5 * static_cast<double>(I) + .9 * static_cast<double>(J) + 1.1 * static_cast<double>(K) + std::cos(.2 * static_cast<double>(I + J + 3 * K));
            }

        return net;
    }

    field<vec> make_volume_net(const uword size_u, const uword size_v, const uword size_w, const uword dimension, const double offset = 0.) {
        field<vec> net(size_u, size_v, size_w);

        for(uword I{0}; I < size_u; ++I)
            for(uword J{0}; J < size_v; ++J)
                for(uword K{0}; K < size_w; ++K) {
                    net(I, J, K).set_size(dimension);
                    for(uword L{0}; L < dimension; ++L) net(I, J, K)(L) = offset + .4 * static_cast<double>(I) + .6 * static_cast<double>(J) + .8 * static_cast<double>(K) + 1.2 * static_cast<double>(L) + std::sin(.15 * static_cast<double>(I + 2 * J + 3 * K + 4 * L));
                }

        return net;
    }

    double bernstein(const uword degree, const uword index, const double u) {
        double result{1.};
        for(uword I{0}; I < index; ++I) result *= static_cast<double>(degree - I) / static_cast<double>(I + 1);
        return result * std::pow(u, static_cast<double>(index)) * std::pow(1. - u, static_cast<double>(degree - index));
    }
} // namespace

TEST_CASE("IGA knot utility functions", "[IGA][IGA.Utility]") {
    SECTION("polynomial degrees and counts") {
        const vec constant{0., 1.};
        CHECK(0 == IGA::compute_order(constant));
        CHECK(1 == IGA::compute_number_of_elements(constant));
        CHECK(1 == IGA::compute_number_of_control_points(constant));

        const vec linear{0., 0., .25, .5, 1., 1.};
        CHECK(1 == IGA::compute_order(linear));
        CHECK(3 == IGA::compute_number_of_elements(linear));
        CHECK(4 == IGA::compute_number_of_control_points(linear));

        const vec quadratic{0., 0., 0., .25, .5, .75, 1., 1., 1.};
        CHECK(2 == IGA::compute_order(quadratic));
        CHECK(4 == IGA::compute_number_of_elements(quadratic));
        CHECK(6 == IGA::compute_number_of_control_points(quadratic));

        const vec cubic_repeated{0., 0., 0., 0., .3, .3, .3, .7, 1., 1., 1., 1.};
        CHECK(3 == IGA::compute_order(cubic_repeated));
        CHECK(3 == IGA::compute_number_of_elements(cubic_repeated));
        CHECK(8 == IGA::compute_number_of_control_points(cubic_repeated));

        const vec quintic{0., 0., 0., 0., 0., 0., .2, .4, .6, .8, 1., 1., 1., 1., 1., 1.};
        CHECK(5 == IGA::compute_order(quintic));
        CHECK(5 == IGA::compute_number_of_elements(quintic));
        CHECK(10 == IGA::compute_number_of_control_points(quintic));
    }

    SECTION("element spans") {
        check_span({2, 3, 4, 5}, IGA::compute_all_element_span(vec{0., 0., 0., .25, .5, .75, 1., 1., 1.}), "uniform quadratic");
        check_span({2, 4, 6}, IGA::compute_all_element_span(vec{0., 0., 0., .3, .3, .7, .7, 1., 1., 1.}), "repeated quadratic");
        check_span({2, 5}, IGA::compute_all_element_span(vec{0., 0., 0., .5, .5, .5, 1., 1., 1.}), "discontinuous quadratic");
        check_span({0, 1, 2, 3}, IGA::compute_all_element_span(vec{0., .5, 1., 1.5, 2.}), "degree zero");
    }

    SECTION("invalid knot vectors") {
        CHECK_THROWS_AS(IGA::compute_order(vec{}), std::invalid_argument);
        CHECK_THROWS_AS(IGA::compute_order(vec{1.}), std::invalid_argument);
        CHECK_THROWS_AS(IGA::compute_order(vec{1., 1., 1.}), std::invalid_argument);
        CHECK_THROWS_AS(IGA::compute_order(vec{0., 0., 1., 1., 1.}), std::invalid_argument);
        CHECK_THROWS_AS(IGA::compute_order(vec{0., 1., std::numeric_limits<double>::quiet_NaN()}), std::invalid_argument);
        CHECK_THROWS_AS(IGA::compute_order(vec{0., 1., std::numeric_limits<double>::infinity()}), std::invalid_argument);
        CHECK_THROWS_AS(BSplineCurve2D(vec{1.}, make_curve_net(1, 2)), std::invalid_argument);
    }

    SECTION("convert field control points to weighted form") {
        field<vec> polygon(3);
        polygon(0) = vec{1., 2., 3.};
        polygon(1) = vec{4., 5., 2.};
        polygon(2) = vec{};

        IGA::convert_to_weighted(polygon);

        CHECK(norm(polygon(0) - vec{3., 6., 3.}) < absolute_margin);
        CHECK(norm(polygon(1) - vec{8., 10., 2.}) < absolute_margin);
        CHECK(polygon(2).empty());

        field<vec> row_polygon(1, 2);
        row_polygon(0, 0) = vec{2., 4., .5};
        row_polygon(0, 1) = vec{-1., 3., 2.};

        IGA::convert_to_weighted(row_polygon);

        CHECK(norm(row_polygon(0, 0) - vec{1., 2., .5}) < absolute_margin);
        CHECK(norm(row_polygon(0, 1) - vec{-2., 6., 2.}) < absolute_margin);
    }

    SECTION("convert matrix control points to weighted form") {
        mat polygon(3, 2);
        polygon.col(0) = vec{1., 2., 3.};
        polygon.col(1) = vec{4., 5., 2.};

        IGA::convert_to_weighted(polygon);

        CHECK(norm(polygon.col(0) - vec{3., 6., 3.}) < absolute_margin);
        CHECK(norm(polygon.col(1) - vec{8., 10., 2.}) < absolute_margin);

        mat single_row(1, 3);
        single_row.row(0) = rowvec{1., 2., 3.};

        IGA::convert_to_weighted(single_row);

        CHECK(norm(single_row.row(0) - rowvec{1., 2., 3.}) < absolute_margin);
    }
}

TEST_CASE("B-spline span evaluation and out-of-domain clamping", "[IGA][IGA.BSpline]") {
    const vec knot{0., 0., 0., .25, .5, .75, 1., 1., 1.};
    const BSplineCurve2D curve(knot, make_curve_net(6, 2));

    CHECK(2 == curve.evaluate_span(0.));
    CHECK(2 == curve.evaluate_span(.1));
    CHECK(2 == curve.evaluate_span(.249999999));
    CHECK(3 == curve.evaluate_span(.25));
    CHECK(3 == curve.evaluate_span(.499999999));
    CHECK(4 == curve.evaluate_span(.5));
    CHECK(4 == curve.evaluate_span(.749999999));
    CHECK(5 == curve.evaluate_span(.75));
    CHECK(5 == curve.evaluate_span(1.));

    CHECK(2 == curve.evaluate_span(-1.));
    CHECK(2 == curve.evaluate_span(-std::numeric_limits<double>::max()));
    CHECK(5 == curve.evaluate_span(2.));
    CHECK(5 == curve.evaluate_span(std::numeric_limits<double>::max()));

    CHECK(curve.evaluate_point(-1.).is_finite());
    CHECK(curve.evaluate_point(2.).is_finite());
    CHECK(curve.evaluate_shape_function(-1.).is_finite());
    CHECK(curve.evaluate_shape_function(2.).is_finite());
    CHECK(curve.evaluate_point_derivative(-1., 2).front().is_finite());
    CHECK(curve.evaluate_point_derivative(2., 2).front().is_finite());

    const vec shifted_knot{-2., -2., -2., -1., 0., 1., 1., 1.};
    const BSplineCurve2D shifted(shifted_knot, make_curve_net(5, 2));

    CHECK(2 == shifted.evaluate_span(-2.));
    CHECK(2 == shifted.evaluate_span(-1.5));
    CHECK(3 == shifted.evaluate_span(-1.));
    CHECK(4 == shifted.evaluate_span(0.));
    CHECK(4 == shifted.evaluate_span(1.));
    CHECK(2 == shifted.evaluate_span(-3.));
    CHECK(4 == shifted.evaluate_span(2.));

    const vec discontinuous{0., 0., 0., .5, .5, .5, 1., 1., 1.};
    const BSplineCurve2D jump(discontinuous, make_curve_net(6, 2));

    CHECK(2 == jump.evaluate_span(.499999999));
    CHECK(5 == jump.evaluate_span(.5));
    CHECK(5 == jump.evaluate_span(.500000001));
}

TEST_CASE("Partition of unity and non-negativity", "[IGA][IGA.BSpline]") {
    SECTION("B-spline curve") {
        const BSplineCurve2D curve(vec{0., 0., 0., 0., .25, .5, .75, 1., 1., 1., 1.}, make_curve_net(7, 2));

        for(const auto u : {0., .05, .1, .25, .4, .5, .75, .9, .999, 1.}) {
            const auto shape = curve.evaluate_shape_function(u);
            const auto derivative = curve.evaluate_shape_function_derivative(u, 4);

            CHECK(1. == Approx(accu(shape)).epsilon(relative_epsilon).margin(absolute_margin));
            CHECK(shape.min() >= -absolute_margin);

            for(uword I{1}; I < 5; ++I) CHECK(std::fabs(accu(derivative(I))) < 1E-9);
        }
    }

    SECTION("B-spline surface") {
        const BSplineSurface2D surface(vec{0., 0., 0., .5, 1., 1., 1.}, vec{0., 0., 0., .3, .6, 1., 1., 1.}, make_surface_net(4, 5, 2));

        for(const auto& [u, v] : std::vector<std::pair<double, double>>{{0., 0.}, {.1, .9}, {.25, .5}, {.4, .7}, {.9, .2}, {1., 1.}}) {
            const auto shape = surface.evaluate_shape_function(u, v);
            const auto derivative = surface.evaluate_shape_function_derivative(u, v, 3, 3);

            CHECK(1. == Approx(accu(shape)).epsilon(relative_epsilon).margin(absolute_margin));
            CHECK(shape.min() >= -absolute_margin);

            for(uword I{0}; I < 4; ++I)
                for(uword J{0}; J < 4; ++J)
                    if(I + J > 0) CHECK(std::fabs(accu(derivative(I, J))) < 1E-9);
        }
    }

    SECTION("B-spline volume") {
        const BSplineVolume3D volume(vec{0., 0., 0., .5, 1., 1., 1.}, vec{0., 0., 0., .4, 1., 1., 1.}, vec{0., 0., 0., .6, 1., 1., 1.}, make_volume_net(4, 4, 4, 3));

        for(const auto& parameter : std::vector<vec>{{0., 0., 0.}, {.1, .9, .2}, {.25, .5, .75}, {.4, .7, .3}, {.9, .2, .8}, {1., 1., 1.}}) {
            const auto shape = volume.evaluate_shape_function(parameter(0), parameter(1), parameter(2));
            const auto derivative = volume.evaluate_shape_function_derivative(parameter(0), parameter(1), parameter(2), 2, 2, 2);

            CHECK(1. == Approx(accu(shape)).epsilon(relative_epsilon).margin(absolute_margin));
            CHECK(shape.min() >= -absolute_margin);

            for(uword I{0}; I < 3; ++I)
                for(uword J{0}; J < 3; ++J)
                    for(uword K{0}; K < 3; ++K)
                        if(I + J + K > 0) CHECK(std::fabs(accu(derivative(I, J, K))) < 1E-8);
        }
    }

    SECTION("NURBS curve, surface and volume") {
        const auto w = 1. / std::sqrt(2.);

        field<vec> curve_net(9);
        curve_net(0) = vec{1., 0., 1.};

        const std::vector<vec> circle{{1., 1., w}, {0., 1., 1.}, {-1., 1., w}, {-1., 0., 1.}, {-1., -1., w}, {0., -1., 1.}, {1., -1., w}, {1., 0., 1.}};
        for(uword I{0}; I < circle.size(); ++I) curve_net(I + 1) = circle[I];
        IGA::convert_to_weighted(curve_net);

        const NURBSCurve2D curve(vec{0., 0., 0., .25, .25, .5, .5, .75, .75, 1., 1., 1.}, std::move(curve_net));

        for(const auto u : {0., .13, .25, .37, .5, .63, .75, .87, 1.}) {
            const auto shape = curve.evaluate_shape_function(u);
            CHECK(1. == Approx(accu(shape)).epsilon(relative_epsilon).margin(absolute_margin));
            CHECK(shape.min() >= -absolute_margin);
        }

        field<vec> surface_net(3, 3);
        for(uword I{0}; I < 3; ++I)
            for(uword J{0}; J < 3; ++J) surface_net(I, J) = vec{.4 * static_cast<double>(I), .7 * static_cast<double>(J), .3 * static_cast<double>(I + J), 1. + .2 * static_cast<double>(I + 1) * static_cast<double>(J + 1)};
        IGA::convert_to_weighted(surface_net);

        const NURBSSurface2D surface(vec{0., 0., 0., 1., 1., 1.}, vec{0., 0., 0., 1., 1., 1.}, std::move(surface_net));

        for(const auto& [u, v] : std::vector<std::pair<double, double>>{{0., 0.}, {.2, .3}, {.5, .5}, {.75, .9}, {1., 1.}}) {
            const auto shape = surface.evaluate_shape_function(u, v);
            CHECK(1. == Approx(accu(shape)).epsilon(relative_epsilon).margin(absolute_margin));
            CHECK(shape.min() >= -absolute_margin);
        }

        field<vec> volume_net(3, 3, 3);
        for(uword I{0}; I < 3; ++I)
            for(uword J{0}; J < 3; ++J)
                for(uword K{0}; K < 3; ++K) volume_net(I, J, K) = vec{.3 * static_cast<double>(I), .5 * static_cast<double>(J), .7 * static_cast<double>(K), 1. + .1 * static_cast<double>(I + 1) * static_cast<double>(J + 1) * static_cast<double>(K + 1)};
        IGA::convert_to_weighted(volume_net);

        const NURBSVolume3D volume(vec{0., 0., 0., 1., 1., 1.}, vec{0., 0., 0., 1., 1., 1.}, vec{0., 0., 0., 1., 1., 1.}, std::move(volume_net));

        for(const auto& parameter : std::vector<vec>{{0., 0., 0.}, {.2, .3, .4}, {.5, .5, .5}, {.8, .6, .9}, {1., 1., 1.}}) {
            const auto shape = volume.evaluate_shape_function(parameter(0), parameter(1), parameter(2));
            CHECK(1. == Approx(accu(shape)).epsilon(relative_epsilon).margin(absolute_margin));
            CHECK(shape.min() >= -absolute_margin);
        }
    }
}

TEST_CASE("Degree zero B-spline edge cases", "[IGA][IGA.BSpline]") {
    SECTION("piecewise constant curve") {
        field<vec> net(3);
        net(0) = vec{2., 3.};
        net(1) = vec{-1., 4.};
        net(2) = vec{5., -2.};

        const BSplineCurve2D curve(vec{0., .5, 1., 1.5}, std::move(net));

        CHECK(0 == curve.get_order());
        CHECK(3 == curve.get_number_of_control_points());
        CHECK(3 == curve.get_all_element_span().n_elem);

        CHECK(0 == curve.evaluate_span(0.));
        CHECK(0 == curve.evaluate_span(.499999));
        CHECK(1 == curve.evaluate_span(.5));
        CHECK(1 == curve.evaluate_span(.999999));
        CHECK(2 == curve.evaluate_span(1.));
        CHECK(2 == curve.evaluate_span(1.5));

        CHECK(norm(curve.evaluate_point(.1) - vec{2., 3.}) < absolute_margin);
        CHECK(norm(curve.evaluate_point(.75) - vec{-1., 4.}) < absolute_margin);
        CHECK(norm(curve.evaluate_point(1.25) - vec{5., -2.}) < absolute_margin);

        const auto basis = curve.evaluate_basis(.75);
        REQUIRE(1 == basis.n_elem);
        CHECK(1. == Approx(basis(0)));

        const auto point_derivative = curve.evaluate_point_derivative(.75, 2);
        const auto shape_derivative = curve.evaluate_shape_function_derivative(.75, 2);

        for(uword I{1}; I < 3; ++I) {
            CHECK(0. == Approx(norm(point_derivative(I))));
            CHECK(0. == Approx(norm(shape_derivative(I))));
        }
    }

    SECTION("single control point") {
        field<vec> net(1);
        net(0) = vec{-3., 7.};

        const BSplineCurve2D curve(vec{0., 1.}, std::move(net));

        CHECK(0 == curve.get_order());
        CHECK(1 == curve.get_number_of_control_points());
        CHECK(0 == curve.evaluate_span(.5));
        CHECK(norm(curve.evaluate_point(.5) - vec{-3., 7.}) < absolute_margin);
        CHECK(norm(curve.evaluate_point(2.) - vec{-3., 7.}) < absolute_margin);
    }
}

TEST_CASE("B-spline derivatives above the polynomial degree vanish", "[IGA][IGA.BSpline]") {
    SECTION("curve") {
        const BSplineCurve3D curve(vec{0., 0., 0., 0., .3, .7, 1., 1., 1., 1.}, make_curve_net(6, 3));

        const auto basis_derivative = curve.evaluate_basis_derivative(.37, 7);
        const auto point_derivative = curve.evaluate_point_derivative(.37, 7);
        const auto shape_derivative = curve.evaluate_shape_function_derivative(.37, 7);

        for(uword I{1}; I < 8; ++I) {
            if(I > 3) CHECK(norm(basis_derivative.row(I)) < absolute_margin);
            if(I > 3) CHECK(norm(point_derivative(I)) < absolute_margin);
            if(I > 3) CHECK(norm(shape_derivative(I)) < absolute_margin);
        }
    }

    SECTION("surface") {
        const BSplineSurface3D surface(vec{0., 0., 0., .5, 1., 1., 1.}, vec{0., 0., 1., 1.}, make_surface_net(4, 2, 3));

        const auto point_derivative = surface.evaluate_point_derivative(.37, .41, 4, 3);
        const auto shape_derivative = surface.evaluate_shape_function_derivative(.37, .41, 4, 3);

        for(uword I{0}; I < 5; ++I)
            for(uword J{0}; J < 4; ++J)
                if(I > 2 || J > 1) {
                    CHECK(norm(point_derivative(I, J)) < absolute_margin);
                    CHECK(norm(vectorise(shape_derivative(I, J))) < absolute_margin);
                }
    }

    SECTION("volume") {
        const BSplineVolume3D volume(vec{0., 0., 0., .5, 1., 1., 1.}, vec{0., 0., 1., 1.}, vec{0., 0., 1., 1.}, make_volume_net(4, 2, 2, 3));

        const auto point_derivative = volume.evaluate_point_derivative(.37, .41, .47, 4);
        const auto shape_derivative = volume.evaluate_shape_function_derivative(.37, .41, .47, 4, 4, 4);

        for(uword I{0}; I < 5; ++I)
            for(uword J{0}; J < 5; ++J)
                for(uword K{0}; K < 5; ++K)
                    if(I > 2 || J > 1 || K > 1) {
                        CHECK(norm(point_derivative(I, J, K)) < absolute_margin);
                        CHECK(norm(vectorise(shape_derivative(I, J, K))) < absolute_margin);
                    }
    }
}

TEST_CASE("Rational derivatives above the polynomial degree remain non-zero", "[IGA][IGA.NURBS]") {
    const auto w = 1. / std::sqrt(2.);

    field<vec> net(9);
    net(0) = vec{1., 0., 1.};
    const std::vector<vec> circle{{1., 1., w}, {0., 1., 1.}, {-1., 1., w}, {-1., 0., 1.}, {-1., -1., w}, {0., -1., 1.}, {1., -1., w}, {1., 0., 1.}};
    for(uword I{0}; I < circle.size(); ++I) net(I + 1) = circle[I];
    IGA::convert_to_weighted(net);

    const NURBSCurve2D curve(vec{0., 0., 0., .25, .25, .5, .5, .75, .75, 1., 1., 1.}, std::move(net));

    const auto point_derivative = curve.evaluate_point_derivative(.3, 6);
    const auto shape_derivative = curve.evaluate_shape_function_derivative(.3, 6);

    for(uword I{3}; I < 7; ++I) {
        CHECK(norm(point_derivative(I)) > 1E-6);
        CHECK(norm(shape_derivative(I)) > 1E-6);
    }
}

TEST_CASE("Point derivatives agree with shape function contraction", "[IGA][IGA.BSpline]") {
    SECTION("B-spline curve") {
        const auto net = make_curve_net(7, 3);
        const BSplineCurve3D curve(vec{0., 0., 0., 0., .25, .5, .75, 1., 1., 1., 1.}, field<vec>(net));

        for(const auto u : {.1, .3, .5, .8}) {
            const auto point = curve.evaluate_point_derivative(u, 3);
            const auto shape = curve.evaluate_shape_function_derivative(u, 3);

            for(uword K{0}; K < 4; ++K) {
                vec contraction(3, fill::zeros);
                for(uword I{0}; I < shape(K).n_elem; ++I) contraction += shape(K)(I) * net(I);
                check_close(point(K), contraction, 1E-12, "curve derivative contraction");
            }
        }
    }

    SECTION("B-spline surface") {
        const auto net = make_surface_net(4, 4, 3);
        const BSplineSurface3D surface(vec{0., 0., 0., .5, 1., 1., 1.}, vec{0., 0., 0., .5, 1., 1., 1.}, field<vec>(net));

        const auto point = surface.evaluate_point_derivative(.37, .43, 2, 2);
        const auto shape = surface.evaluate_shape_function_derivative(.37, .43, 2, 2);

        for(uword I{0}; I < 3; ++I)
            for(uword J{0}; J < 3; ++J) {
                vec contraction(3, fill::zeros);
                for(uword K{0}; K < net.n_rows; ++K)
                    for(uword L{0}; L < net.n_cols; ++L) contraction += shape(I, J)(K, L) * net(K, L);
                check_close(point(I, J), contraction, 1E-12, "surface derivative contraction");
            }
    }

    SECTION("B-spline volume") {
        const auto net = make_volume_net(3, 3, 3, 3);
        const BSplineVolume3D volume(vec{0., 0., .5, 1., 1.}, vec{0., 0., .5, 1., 1.}, vec{0., 0., .5, 1., 1.}, field<vec>(net));

        const auto point = volume.evaluate_point_derivative(.37, .43, .49, 2);
        const auto shape = volume.evaluate_shape_function_derivative(.37, .43, .49, 2, 2, 2);

        for(uword I{0}; I < 3; ++I)
            for(uword J{0}; J < 3; ++J)
                for(uword K{0}; K < 3; ++K) {
                    vec contraction(3, fill::zeros);
                    for(uword L{0}; L < net.n_rows; ++L)
                        for(uword M{0}; M < net.n_cols; ++M)
                            for(uword N{0}; N < net.n_slices; ++N) contraction += shape(I, J, K)(L, M, N) * net(L, M, N);
                    check_close(point(I, J, K), contraction, 1E-12, "volume derivative contraction");
                }
    }

    SECTION("NURBS curve and surface") {
        field<vec> net(5);
        net(0) = vec{0., 1., 0., 1.};
        net(1) = vec{1., 2., 1., 2.};
        net(2) = vec{3., -1., 2., .5};
        net(3) = vec{4., 0., -1., 3.};
        net(4) = vec{5., 1., 0., 1.5};
        IGA::convert_to_weighted(net);

        const NURBSCurve3D curve(vec{0., 0., 0., 0., .5, 1., 1., 1., 1.}, field<vec>(net));

        const auto point = curve.evaluate_point_derivative(.37, 4);
        const auto shape = curve.evaluate_shape_function_derivative(.37, 4);

        for(uword K{0}; K < 5; ++K) {
            vec contraction(3, fill::zeros);
            for(uword I{0}; I < shape(K).n_elem; ++I) contraction += shape(K)(I) * (net(I).head(3) / net(I).back());
            check_close(point(K), contraction, 1E-11, "NURBS curve derivative contraction");
        }
    }
}

TEST_CASE("Analytic derivatives agree with finite differences", "[IGA][IGA.BSpline]") {
    SECTION("B-spline curve") {
        const BSplineCurve3D curve(vec{0., 0., 0., 0., .3, .7, 1., 1., 1., 1.}, make_curve_net(6, 3));

        constexpr auto u = .37;
        constexpr auto h = 1E-5;
        const auto analytic = curve.evaluate_point_derivative(u, 2);
        const vec forward = (curve.evaluate_point(u + h) - curve.evaluate_point(u - h)) / (2. * h);
        const vec backward = (curve.evaluate_point(u + h) - 2. * curve.evaluate_point(u) + curve.evaluate_point(u - h)) / (h * h);

        check_close(analytic(1), forward, 1E-7, "curve first derivative");
        check_close(analytic(2), backward, 1E-4, "curve second derivative");
    }

    SECTION("B-spline surface") {
        const BSplineSurface3D surface(vec{0., 0., 0., .5, 1., 1., 1.}, vec{0., 0., 0., .4, 1., 1., 1.}, make_surface_net(4, 4, 3));

        constexpr auto u = .37;
        constexpr auto v = .43;
        constexpr auto h = 1E-5;
        const auto analytic = surface.evaluate_point_derivative(u, v, 1, 1);

        const vec du = (surface.evaluate_point(u + h, v) - surface.evaluate_point(u - h, v)) / (2. * h);
        const vec dv = (surface.evaluate_point(u, v + h) - surface.evaluate_point(u, v - h)) / (2. * h);
        const vec duv = (surface.evaluate_point(u + h, v + h) - surface.evaluate_point(u + h, v - h) - surface.evaluate_point(u - h, v + h) + surface.evaluate_point(u - h, v - h)) / (4. * h * h);

        check_close(analytic(1, 0), du, 1E-7, "surface u derivative");
        check_close(analytic(0, 1), dv, 1E-7, "surface v derivative");
        check_close(analytic(1, 1), duv, 1E-4, "surface mixed derivative");
    }

    SECTION("B-spline volume") {
        const BSplineVolume3D volume(vec{0., 0., 0., .5, 1., 1., 1.}, vec{0., 0., 0., .4, 1., 1., 1.}, vec{0., 0., 0., .6, 1., 1., 1.}, make_volume_net(4, 4, 4, 3));

        constexpr auto u = .37;
        constexpr auto v = .43;
        constexpr auto w = .49;
        constexpr auto h = 1E-5;
        const auto analytic = volume.evaluate_point_derivative(u, v, w, 1);

        const vec du = (volume.evaluate_point(u + h, v, w) - volume.evaluate_point(u - h, v, w)) / (2. * h);
        const vec dv = (volume.evaluate_point(u, v + h, w) - volume.evaluate_point(u, v - h, w)) / (2. * h);
        const vec dw = (volume.evaluate_point(u, v, w + h) - volume.evaluate_point(u, v, w - h)) / (2. * h);

        check_close(analytic(1, 0, 0), du, 1E-7, "volume u derivative");
        check_close(analytic(0, 1, 0), dv, 1E-7, "volume v derivative");
        check_close(analytic(0, 0, 1), dw, 1E-7, "volume w derivative");
    }

    SECTION("NURBS curve, surface and volume") {
        field<vec> net(5);
        net(0) = vec{0., 1., 0., 1.};
        net(1) = vec{1., 2., 1., 2.};
        net(2) = vec{3., -1., 2., .5};
        net(3) = vec{4., 0., -1., 3.};
        net(4) = vec{5., 1., 0., 1.5};
        IGA::convert_to_weighted(net);

        const NURBSCurve3D curve(vec{0., 0., 0., 0., .5, 1., 1., 1., 1.}, field<vec>(net));

        constexpr auto u = .37;
        constexpr auto h = 1E-5;
        const auto analytic = curve.evaluate_point_derivative(u, 2);
        const vec forward = (curve.evaluate_point(u + h) - curve.evaluate_point(u - h)) / (2. * h);
        const vec backward = (curve.evaluate_point(u + h) - 2. * curve.evaluate_point(u) + curve.evaluate_point(u - h)) / (h * h);

        check_close(analytic(1), forward, 1E-7, "NURBS curve first derivative");
        check_close(analytic(2), backward, 1E-4, "NURBS curve second derivative");

        field<vec> surface_net(3, 3);
        for(uword I{0}; I < 3; ++I)
            for(uword J{0}; J < 3; ++J) surface_net(I, J) = vec{.4 * static_cast<double>(I), .7 * static_cast<double>(J), .3 * static_cast<double>(I + J), 1. + .2 * static_cast<double>(I + 1) * static_cast<double>(J + 1)};
        IGA::convert_to_weighted(surface_net);

        const NURBSSurface3D surface(vec{0., 0., 0., 1., 1., 1.}, vec{0., 0., 0., 1., 1., 1.}, field<vec>(surface_net));

        constexpr auto v = .43;
        const auto surface_analytic = surface.evaluate_point_derivative(u, v, 1, 1);
        const vec surface_du = (surface.evaluate_point(u + h, v) - surface.evaluate_point(u - h, v)) / (2. * h);
        const vec surface_dv = (surface.evaluate_point(u, v + h) - surface.evaluate_point(u, v - h)) / (2. * h);
        const vec surface_duv = (surface.evaluate_point(u + h, v + h) - surface.evaluate_point(u + h, v - h) - surface.evaluate_point(u - h, v + h) + surface.evaluate_point(u - h, v - h)) / (4. * h * h);

        check_close(surface_analytic(1, 0), surface_du, 1E-7, "NURBS surface u derivative");
        check_close(surface_analytic(0, 1), surface_dv, 1E-7, "NURBS surface v derivative");
        check_close(surface_analytic(1, 1), surface_duv, 1E-4, "NURBS surface mixed derivative");

        field<vec> volume_net(3, 3, 3);
        for(uword I{0}; I < 3; ++I)
            for(uword J{0}; J < 3; ++J)
                for(uword K{0}; K < 3; ++K) volume_net(I, J, K) = vec{.3 * static_cast<double>(I), .5 * static_cast<double>(J), .7 * static_cast<double>(K), 1. + .1 * static_cast<double>(I + 1) * static_cast<double>(J + 1) * static_cast<double>(K + 1)};
        IGA::convert_to_weighted(volume_net);

        const NURBSVolume3D volume(vec{0., 0., 0., 1., 1., 1.}, vec{0., 0., 0., 1., 1., 1.}, vec{0., 0., 0., 1., 1., 1.}, field<vec>(volume_net));

        constexpr auto w = .49;
        const auto volume_analytic = volume.evaluate_point_derivative(u, v, w, 1);
        const vec volume_du = (volume.evaluate_point(u + h, v, w) - volume.evaluate_point(u - h, v, w)) / (2. * h);
        const vec volume_dv = (volume.evaluate_point(u, v + h, w) - volume.evaluate_point(u, v - h, w)) / (2. * h);
        const vec volume_dw = (volume.evaluate_point(u, v, w + h) - volume.evaluate_point(u, v, w - h)) / (2. * h);

        check_close(volume_analytic(1, 0, 0), volume_du, 1E-7, "NURBS volume u derivative");
        check_close(volume_analytic(0, 1, 0), volume_dv, 1E-7, "NURBS volume v derivative");
        check_close(volume_analytic(0, 0, 1), volume_dw, 1E-7, "NURBS volume w derivative");
    }
}

TEST_CASE("NURBS with unit weights equals B-spline", "[IGA][IGA.NURBS]") {
    SECTION("curve") {
        auto net = make_curve_net(6, 3);
        auto weighted = net;
        weighted.for_each([](vec& point) { point.insert_rows(point.n_elem, vec{1.}); });

        const vec knot{0., 0., 0., 0., .3, .7, 1., 1., 1., 1.};
        const BSplineCurve3D bspline(knot, std::move(net));
        const NURBSCurve3D nurbs(knot, std::move(weighted));

        for(const auto u : {0., .15, .37, .5, .83, 1.}) {
            check_close(bspline.evaluate_point(u), nurbs.evaluate_point(u), 1E-12, "curve point");
            check_close(bspline.evaluate_shape_function(u), nurbs.evaluate_shape_function(u), 1E-12, "curve shape");

            const auto bspline_derivative = bspline.evaluate_point_derivative(u, 4);
            const auto nurbs_derivative = nurbs.evaluate_point_derivative(u, 4);

            for(uword I{0}; I < 5; ++I) check_close(bspline_derivative(I), nurbs_derivative(I), 1E-11, "curve derivative");
        }
    }

    SECTION("surface") {
        auto net = make_surface_net(4, 4, 3);
        auto weighted = net;
        weighted.for_each([](vec& point) { point.insert_rows(point.n_elem, vec{1.}); });

        const vec knot_u{0., 0., 0., .5, 1., 1., 1.};
        const vec knot_v{0., 0., 0., .4, 1., 1., 1.};
        const BSplineSurface3D bspline(knot_u, knot_v, std::move(net));
        const NURBSSurface3D nurbs(knot_u, knot_v, std::move(weighted));

        for(const auto& [u, v] : std::vector<std::pair<double, double>>{{0., 0.}, {.2, .3}, {.5, .5}, {.8, .9}, {1., 1.}}) {
            check_close(bspline.evaluate_point(u, v), nurbs.evaluate_point(u, v), 1E-12, "surface point");

            const auto bspline_derivative = bspline.evaluate_point_derivative(u, v, 3, 3);
            const auto nurbs_derivative = nurbs.evaluate_point_derivative(u, v, 3, 3);

            for(uword I{0}; I < 4; ++I)
                for(uword J{0}; J < 4; ++J) check_close(bspline_derivative(I, J), nurbs_derivative(I, J), 1E-11, "surface derivative");
        }
    }
}

TEST_CASE("Clamped endpoint and corner interpolation", "[IGA][IGA.BSpline]") {
    SECTION("curve endpoints") {
        auto net = make_curve_net(6, 3);
        const BSplineCurve3D bspline(vec{0., 0., 0., 0., .3, .7, 1., 1., 1., 1.}, field<vec>(net));

        check_close(bspline.evaluate_point(0.), net(0), 1E-12, "B-spline start");
        check_close(bspline.evaluate_point(1.), net(5), 1E-12, "B-spline end");

        auto weighted = net;
        weighted.for_each([](vec& point) { point.insert_rows(point.n_elem, vec{2.}); });
        IGA::convert_to_weighted(weighted);
        const NURBSCurve3D nurbs(vec{0., 0., 0., 0., .3, .7, 1., 1., 1., 1.}, std::move(weighted));

        check_close(nurbs.evaluate_point(0.), net(0), 1E-12, "NURBS start");
        check_close(nurbs.evaluate_point(1.), net(5), 1E-12, "NURBS end");
    }

    SECTION("surface corners") {
        auto net = make_surface_net(4, 4, 3);
        const BSplineSurface3D bspline(vec{0., 0., 0., .5, 1., 1., 1.}, vec{0., 0., 0., .4, 1., 1., 1.}, field<vec>(net));

        check_close(bspline.evaluate_point(0., 0.), net(0, 0), 1E-12, "B-spline corner 00");
        check_close(bspline.evaluate_point(0., 1.), net(0, 3), 1E-12, "B-spline corner 01");
        check_close(bspline.evaluate_point(1., 0.), net(3, 0), 1E-12, "B-spline corner 10");
        check_close(bspline.evaluate_point(1., 1.), net(3, 3), 1E-12, "B-spline corner 11");

        auto weighted = net;
        weighted.for_each([](vec& point) { point.insert_rows(point.n_elem, vec{3.}); });
        IGA::convert_to_weighted(weighted);
        const NURBSSurface3D nurbs(vec{0., 0., 0., .5, 1., 1., 1.}, vec{0., 0., 0., .4, 1., 1., 1.}, std::move(weighted));

        check_close(nurbs.evaluate_point(0., 0.), net(0, 0), 1E-12, "NURBS corner 00");
        check_close(nurbs.evaluate_point(0., 1.), net(0, 3), 1E-12, "NURBS corner 01");
        check_close(nurbs.evaluate_point(1., 0.), net(3, 0), 1E-12, "NURBS corner 10");
        check_close(nurbs.evaluate_point(1., 1.), net(3, 3), 1E-12, "NURBS corner 11");
    }

    SECTION("volume corners") {
        auto net = make_volume_net(3, 3, 3, 3);
        const BSplineVolume3D bspline(vec{0., 0., .5, 1., 1.}, vec{0., 0., .5, 1., 1.}, vec{0., 0., .5, 1., 1.}, field<vec>(net));

        for(const auto& [fst, snd] : std::vector<std::pair<vec, uvec>>{{{0, 0, 0}, {0, 0, 0}}, {{0, 0, 1}, {0, 0, 2}}, {{0, 1, 0}, {0, 2, 0}}, {{1, 1, 1}, {2, 2, 2}}})
            check_close(bspline.evaluate_point(fst(0), fst(1), fst(2)), net(snd(0), snd(1), snd(2)), 1E-12, "B-spline volume corner");

        auto weighted = net;
        weighted.for_each([](vec& point) { point.insert_rows(point.n_elem, vec{4.}); });
        IGA::convert_to_weighted(weighted);
        const NURBSVolume3D nurbs(vec{0., 0., .5, 1., 1.}, vec{0., 0., .5, 1., 1.}, vec{0., 0., .5, 1., 1.}, std::move(weighted));

        for(const auto& [fst, snd] : std::vector<std::pair<vec, uvec>>{{{0, 0, 0}, {0, 0, 0}}, {{0, 0, 1}, {0, 0, 2}}, {{0, 1, 0}, {0, 2, 0}}, {{1, 1, 1}, {2, 2, 2}}})
            check_close(nurbs.evaluate_point(fst(0), fst(1), fst(2)), net(snd(0), snd(1), snd(2)), 1E-12, "NURBS volume corner");
    }
}

TEST_CASE("Bezier basis agrees with Bernstein polynomials", "[IGA][IGA.BSpline]") {
    for(uword degree = 1; degree <= 5; ++degree) {
        DYNAMIC_SECTION("degree " << degree) {
            vec knot(2 * degree + 2, fill::zeros);
            for(uword I{degree + 1}; I < knot.n_elem; ++I) knot(I) = 1.;

            const BSplineCurve2D curve(knot, make_curve_net(degree + 1, 2));
            const auto net = make_curve_net(degree + 1, 2);

            for(const auto u : {0., .05, .2, .5, .7, .95, 1.}) {
                const auto basis = curve.evaluate_basis(u);

                REQUIRE(basis.n_elem == degree + 1);

                for(uword I{0}; I <= degree; ++I) CHECK(basis(I) == Approx(bernstein(degree, I, u)).epsilon(relative_epsilon).margin(absolute_margin));

                const auto point = curve.evaluate_point(u);
                double expected{0.};
                for(uword I{0}; I <= degree; ++I) expected += net(I)(0) * bernstein(degree, I, u);
                CHECK(point(0) == Approx(expected).epsilon(relative_epsilon).margin(absolute_margin));
            }
        }
    }
}

TEST_CASE("Control polygon and size accessors", "[IGA][IGA.BSpline]") {
    const vec knot{0., 0., 0., .5, 1., 1., 1.};

    BSplineCurve3D curve(knot);
    CHECK(curve.get_order() == 2);
    CHECK(curve.get_number_of_control_points() == 4);
    CHECK(curve.get_knot().n_elem == knot.n_elem);
    CHECK(curve.get_all_element_span().n_elem == 2);

    auto net = make_curve_net(4, 3);
    curve.set_control_polygon(net);
    check_close(curve.evaluate_point(0.), net(0), 1E-12, "copied control polygon");

    auto replacement = make_curve_net(4, 3, 10.);
    curve.set_control_polygon(std::move(replacement));
    check_close(curve.evaluate_point(1.), net(3) + 10., 1E-12, "moved control polygon");

    const BSplineSurface3D surface(vec{0., 0., 1., 1.}, vec{0., 0., 0., .5, 1., 1., 1.}, make_surface_net(2, 4, 3));
    const auto surface_size = surface.get_number_of_control_points();
    CHECK(surface_size(0) == 2);
    CHECK(surface_size(1) == 4);

    const BSplineVolume3D volume(vec{0., 0., 1., 1.}, vec{0., 0., 1., 1.}, vec{0., 0., 0., .5, 1., 1., 1.}, make_volume_net(2, 2, 4, 3));
    const auto volume_size = volume.get_number_of_control_points();
    CHECK(volume_size(0) == 2);
    CHECK(volume_size(1) == 2);
    CHECK(volume_size(2) == 4);
}

TEST_CASE("Shape function storage sizes", "[IGA][IGA.BSpline]") {
    const BSplineCurve2D curve(vec{0., 0., 0., .5, 1., 1., 1.}, make_curve_net(4, 2));
    const auto curve_shape = curve.evaluate_shape_function(.3);
    CHECK(curve_shape.n_elem == 4);

    const BSplineSurface2D surface(vec{0., 0., 0., .5, 1., 1., 1.}, vec{0., 0., 1., 1.}, make_surface_net(4, 2, 2));
    const auto surface_shape = surface.evaluate_shape_function(.3, .4);
    CHECK(surface_shape.n_rows == 4);
    CHECK(surface_shape.n_cols == 2);

    const BSplineVolume3D volume(vec{0., 0., 0., .5, 1., 1., 1.}, vec{0., 0., 1., 1.}, vec{0., 0., 1., 1.}, make_volume_net(4, 2, 2, 3));
    const auto volume_shape = volume.evaluate_shape_function(.3, .4, .6);
    CHECK(volume_shape.n_rows == 4);
    CHECK(volume_shape.n_cols == 2);
    CHECK(volume_shape.n_slices == 2);
}

TEST_CASE("B-spline Span Lookup", "[IGA][IGA.BSpline]") {
    const auto curve = BSplineCurve2D(vec{0., 0., 0., .1, .3, .7, 1., 1., 1.});

    REQUIRE(5 == curve.evaluate_span(.9));
    REQUIRE(2 == curve.evaluate_span(.0));
    REQUIRE(5 == curve.evaluate_span(1.));
}

TEST_CASE("B-spline Basis Functions", "[IGA][IGA.BSpline]") {
    const auto curve = BSplineCurve2D(vec{0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5});

    constexpr auto parameter = 2.5;

    const auto basis = curve.evaluate_basis(parameter);

    REQUIRE(basis(0) == Approx(.5 * (3. - parameter) * (3. - parameter)));
    REQUIRE(basis(1) == Approx(-5.5 + (5. - parameter) * parameter));
    REQUIRE(basis(2) == Approx(.5 * (parameter - 2.) * (parameter - 2.)));

    const auto derivative = curve.evaluate_basis_derivative(parameter, 4);

    REQUIRE(derivative(1, 0) == Approx(parameter - 3.));
    REQUIRE(derivative(1, 1) == Approx(5. - 2. * parameter));
    REQUIRE(derivative(1, 2) == Approx(parameter - 2.));
    REQUIRE(derivative(2, 0) == Approx(1.));
    REQUIRE(derivative(2, 1) == Approx(-2.));
    REQUIRE(derivative(2, 2) == Approx(1.));
}

TEST_CASE("B-spline Point Derivative", "[IGA][IGA.Curve]") {
    const auto curve = BSplineCurve3D(vec{0, 0, 0, 1, 2, 3, 3, 3});
    const auto net = make_curve_net(5, 3);

    const auto point = curve.evaluate_point_derivative(2.5, net, 2)(2);
    const auto shape = curve.evaluate_shape_function_derivative(2.5, 2)(2);

    vec reference(3, fill::zeros);

    for(auto I = 0; I < 5; ++I) reference += net(I) * shape(I);

    REQUIRE(norm(point) == Approx(norm(reference)).epsilon(1E-10));
}

TEST_CASE("B-spline Surface Point", "[IGA][IGA.Surface]") {
    const auto surface = BSplineSurface4D(vec{0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, vec{0, 0, 0, 1, 2, 3, 3, 3});

    field<vec> net(8, 5);
    net(2, 1) = vec{0, 2, 4, 1};
    net(2, 2) = vec{0, 6, 4, 2};
    net(2, 3) = vec{0, 2, 0, 1};
    net(3, 1) = vec{4, 6, 8, 2};
    net(3, 2) = vec{12, 24, 12, 6};
    net(3, 3) = vec{4, 6, 0, 2};
    net(4, 1) = vec{4, 2, 4, 1};
    net(4, 2) = vec{8, 6, 4, 2};
    net(4, 3) = vec{4, 2, 0, 1};

    const auto point = surface.evaluate_point(2.5, 1., net);

    REQUIRE(point(0) == Approx(54. / 8.));
    REQUIRE(point(1) == Approx(98. / 8.));
    REQUIRE(point(2) == Approx(68. / 8.));
    REQUIRE(point(3) == Approx(27. / 8.));

    SECTION("Matches Shape Function") {
        const auto shape = surface.evaluate_shape_function(2.5, 1., net);

        vec reference = zeros(4);
        for(uword I{0}; I < shape.n_rows; ++I)
            for(uword J{0}; J < shape.n_cols; ++J)
                if(!net(I, J).empty()) reference += shape(I, J) * net(I, J);

        REQUIRE(norm(reference) == Approx(norm(point)));
    }
}

TEST_CASE("B-spline Surface Point Derivative", "[IGA][IGA.Surface]") {
    const auto surface = BSplineSurface4D(vec{0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, vec{0, 0, 0, 1, 2, 3, 3, 3});
    const auto net = make_surface_net(10, 10, 4);

    const auto point = surface.evaluate_point_derivative(0., 0., net, 3, 3);

    SECTION("Boundary Derivative") {
        REQUIRE(norm(point(1, 0) - 2. * (net(1, 0) - net(0, 0))) == Approx(0.));
        REQUIRE(norm(point(0, 1) - 2. * (net(0, 1) - net(0, 0))) == Approx(0.));
    }

    SECTION("Matches Shape Function") {
        const auto shape = surface.evaluate_shape_function_derivative(0., 0., 1, 1)(1, 1);

        vec reference = zeros(4);
        for(uword I{0}; I < shape.n_rows; ++I)
            for(uword J{0}; J < shape.n_cols; ++J) reference += shape(I, J) * net(I, J);

        REQUIRE(norm(point(1, 1)) == Approx(norm(reference)));
    }
}

TEST_CASE("B-spline Volume Point", "[IGA][IGA.Volume]") {
    auto volume = BSplineVolume4D(vec{0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, vec{0, 0, 0, 1, 2, 3, 3, 3}, vec{0, 0, 0, 1, 2, 3, 3, 3});
    const auto net = make_volume_net(10, 10, 10, 4);

    volume.set_control_polygon(net);

    const auto point = volume.evaluate_point(2.5, 1., .5, net);
    const auto shape = volume.evaluate_shape_function(2.5, 1., .5);

    vec reference = zeros(4);

    for(uword I{0}; I < shape.n_rows; ++I)
        for(uword J{0}; J < shape.n_cols; ++J)
            for(uword K{0}; K < shape.n_slices; ++K) reference += shape(I, J, K) * net(I, J, K);

    REQUIRE(norm(point) == Approx(norm(reference)));

    SECTION("Matches Shape Function") {
        const auto point_derivative = volume.evaluate_point_derivative(2.5, 1., .5, 1)(1, 1, 1);
        const auto shape_derivative = volume.evaluate_shape_function_derivative(2.5, 1., .5, 1, 1, 1)(1, 1, 1);

        reference.zeros(4);
        for(uword I{0}; I < shape_derivative.n_rows; ++I)
            for(uword J{0}; J < shape_derivative.n_cols; ++J)
                for(uword K{0}; K < shape_derivative.n_slices; ++K) reference += shape_derivative(I, J, K) * net(I, J, K);

        REQUIRE(norm(point_derivative) == Approx(norm(reference)));
    }
}

TEST_CASE("NURBS Curve Point", "[IGA][IGA.Curve]") {
    const auto curve = NURBSCurve2D(vec{0, 0, 0, 1, 2, 3, 3, 3});

    field<vec> net(5, 1);
    net(0) = {0, 0, 1};
    net(1) = {1, 1, 4};
    net(2) = {3, 2, 1};
    net(3) = {4, 1, 1};
    net(4) = {5, -1, 1};

    const auto reference = net;

    IGA::convert_to_weighted(net);

    const auto point = curve.evaluate_point(1, net);

    REQUIRE(point(0) == Approx(1.4));
    REQUIRE(point(1) == Approx(1.2));

    const auto shape = curve.evaluate_shape_function(1., net);

    vec contracted(3, fill::zeros);
    for(uword I{0}; I < net.n_rows; ++I) contracted += reference(I) * shape(I);

    REQUIRE(point(0) == Approx(contracted(0)));
    REQUIRE(point(1) == Approx(contracted(1)));
}

TEST_CASE("NURBS Curve Point Derivative", "[IGA][IGA.Curve]") {
    // EX4.2
    const auto curve = NURBSCurve2D(vec{0, 0, 0, 1, 1, 1});

    field<vec> net(3, 1);
    net(0) = {1, 0, 1};
    net(1) = {1, 1, 1};
    net(2) = {0, 1, 2};

    const auto reference = net;

    IGA::convert_to_weighted(net);

    auto derivative = curve.evaluate_point_derivative(0, net, 2);
    const auto other = curve.evaluate_point_derivative(1, net, 6);

    REQUIRE(derivative(1)(0) == Approx(0.));
    REQUIRE(derivative(1)(1) == Approx(2.));
    REQUIRE(derivative(2)(0) == Approx(-4.));
    REQUIRE(derivative(2)(1) == Approx(0.));
    REQUIRE(other(1)(0) == Approx(-1.));
    REQUIRE(other(1)(1) == Approx(0.));

    derivative = curve.evaluate_point_derivative(.5, net, 6);

    const auto shape = curve.evaluate_shape_function_derivative(.5, reference, 4)(4);

    vec contracted(3, fill::zeros);
    for(uword I{0}; I < reference.n_rows; ++I)
        if(!reference(I).empty()) contracted += reference(I) * shape(I);

    REQUIRE(norm(contracted.head(2)) == Approx(norm(derivative(4))));
}

TEST_CASE("NURBS Surface Point", "[IGA][IGA.Surface]") {
    const auto surface = NURBSSurface3D(vec{0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, vec{0, 0, 0, 1, 2, 3, 3, 3});

    field<vec> net(5, 4);
    net(2, 1) = vec{0, 2, 4, 1};
    net(2, 2) = vec{0, 6, 4, 2};
    net(2, 3) = vec{0, 2, 0, 1};
    net(3, 1) = vec{4, 6, 8, 2};
    net(3, 2) = vec{12, 24, 12, 6};
    net(3, 3) = vec{4, 6, 0, 2};
    net(4, 1) = vec{4, 2, 4, 1};
    net(4, 2) = vec{8, 6, 4, 2};
    net(4, 3) = vec{4, 2, 0, 1};

    const auto point = surface.evaluate_point(2.5, 1., net);

    REQUIRE(point(0) == Approx(2.));
    REQUIRE(point(1) == Approx(98. / 27.));
    REQUIRE(point(2) == Approx(68. / 27.));
}

TEST_CASE("NURBS Surface Point Derivative", "[IGA][IGA.Surface]") {
    const auto surface = NURBSSurface(vec{0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, vec{0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, 2);

    field<vec> net(8, 8);
    net(2, 2) = vec{2, 1};
    net(2, 3) = vec{6, 1};
    net(2, 4) = vec{7, 2};
    net(3, 2) = vec{1, 1};
    net(3, 3) = vec{9, 1};
    net(3, 4) = vec{3, 1};
    net(4, 2) = vec{4, 1};
    net(4, 3) = vec{5, 1};
    net(4, 4) = vec{8, 1};

    const auto reference = net;

    IGA::convert_to_weighted(net);

    const auto derivative = surface.evaluate_point_derivative(2.5, 2.5, net, 5, 5);

    REQUIRE(derivative(0, 0)(0) == Approx(34. / 5.));
    REQUIRE(derivative(1, 0)(0) == Approx(-64. / 325.));
    REQUIRE(derivative(2, 0)(0) == Approx(-75392. / 21125.));
    REQUIRE(derivative(3, 0)(0) == Approx(-804864. / 1373125.));
    REQUIRE(derivative(4, 0)(0) == Approx(222345216. / 89253125.));
    REQUIRE(derivative(1, 1)(0) == Approx(-4288. / 21125.));
    REQUIRE(derivative(0, 2)(0) == Approx(-223872. / 21125.));

    const auto shape = surface.evaluate_shape_function_derivative(2.5, 2.5, net, 2, 2)(2, 2);

    vec contracted(2, fill::zeros);

    for(auto I = 0; I < 64; ++I)
        if(!reference(I).empty()) contracted += reference(I) * shape(I);

    REQUIRE(derivative(2, 2)(0) == Approx(contracted(0)));
}

TEST_CASE("NURBS Volume Point And Derivative", "[IGA][IGA.Volume]") {
    const auto volume = NURBSVolume3D(vec{0, 0, 0, 1, 2, 3, 4, 4, 5, 5, 5}, vec{0, 0, 0, 1, 2, 3, 3, 3}, vec{0, 0, 0, 1, 2, 3, 3, 3});
    const auto reference = make_volume_net(10, 10, 10, 4);

    auto net = reference;
    IGA::convert_to_weighted(net);

    const auto point = volume.evaluate_point(2.5, 1., .5, net);
    const auto shape = volume.evaluate_shape_function(2.5, 1., .5, net);

    vec contracted = zeros(4);

    for(uword I{0}; I < shape.n_rows; ++I)
        for(uword J{0}; J < shape.n_cols; ++J)
            for(uword K{0}; K < shape.n_slices; ++K) contracted += shape(I, J, K) * reference(I, J, K);

    REQUIRE(norm(point) == Approx(norm(contracted.head(3))));

    const auto derivative = volume.evaluate_point_derivative(2.5, 1., .5, net, 2)(2, 2, 2);
    const auto shape_derivative = volume.evaluate_shape_function_derivative(2.5, 1., .5, net, 2, 2, 2)(2, 2, 2);

    contracted.zeros();

    for(uword I{0}; I < shape_derivative.n_rows; ++I)
        for(uword J{0}; J < shape_derivative.n_cols; ++J)
            for(uword K{0}; K < shape_derivative.n_slices; ++K) contracted += shape_derivative(I, J, K) * reference(I, J, K);

    REQUIRE(norm(derivative) == Approx(norm(contracted.head(3))));
}

//! @}
