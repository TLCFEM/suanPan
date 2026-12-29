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
#include <Toolbox/shape.h>

TEST_CASE("Shoelace Polygon Area", "[Utility][Utility.Shape]") {
    const mat C{{3, 4}, {5, 6}, {9, 5}, {12, 8}, {5, 11}};

    REQUIRE(Approx(30) == suanpan::geometry::shoelace(C));
}

namespace {
    void check_nodal_basis(const unsigned node, const unsigned num_node, const mat& value) {
        REQUIRE(value.n_rows == 1);
        REQUIRE(value.n_cols == num_node);

        for(auto J{0u}; J < num_node; ++J) REQUIRE(value(0, J) == Approx(node == J ? 1. : 0.).margin(1E-12));
    }

    void check_quad(const unsigned num_node) {
        const auto coordinate = suanpan::geometry::quad_node(num_node);

        for(auto I{0u}; I < num_node; ++I) {
            const vec point = coordinate.row(I).t();
            check_nodal_basis(I, num_node, suanpan::shape::quad<order_t::FUNCTION>(point, num_node));
        }

        for(const auto& point : {vec{-.3, .4}, vec{.2, -.6}, vec{.8, .7}}) {
            const auto value = suanpan::shape::quad<order_t::FUNCTION>(point, num_node);
            REQUIRE(value.is_finite());
            REQUIRE(arma::accu(value) == Approx(1.).margin(1E-12));

            const auto grad = suanpan::shape::quad<order_t::DERIVATIVE>(point, num_node);
            constexpr double h = 1E-6;
            for(auto D{0u}; D < 2u; ++D) {
                vec p = point, m = point;
                p(D) += h;
                m(D) -= h;
                const rowvec fd = (suanpan::shape::quad<order_t::FUNCTION>(p, num_node) - suanpan::shape::quad<order_t::FUNCTION>(m, num_node)) / (2. * h);
                for(auto J{0u}; J < num_node; ++J) REQUIRE(grad(D, J) == Approx(fd(J)).margin(1E-5));
            }
        }
    }
} // namespace

TEST_CASE("Interpolation Polynomial Basis", "[Utility][Utility.Shape]") {
    SECTION("Bilinear") {
        const auto N = suanpan::interpolation::linear(-.3, .4);
        REQUIRE(N.n_elem == 4);
        REQUIRE(N(0) == Approx(1.));
        REQUIRE(N(1) == Approx(-.3));
        REQUIRE(N(2) == Approx(.4));
        REQUIRE(N(3) == Approx(-.12));
    }

    SECTION("Trilinear") {
        const auto N = suanpan::interpolation::linear(-.3, .4, .5);
        REQUIRE(N.n_elem == 8);
        REQUIRE(N(0) == Approx(1.));
        REQUIRE(N(1) == Approx(-.3));
        REQUIRE(N(2) == Approx(.4));
        REQUIRE(N(3) == Approx(.5));
        REQUIRE(N(4) == Approx(-.12));
        REQUIRE(N(5) == Approx(.2));
        REQUIRE(N(6) == Approx(-.15));
        REQUIRE(N(7) == Approx(-.06));
    }

    SECTION("Coordinate dispatch") {
        const vec C2{-0.3, 0.4};
        const vec C3{-0.3, 0.4, 0.5};

        REQUIRE(suanpan::interpolation::linear(C2).n_elem == 4);
        REQUIRE(suanpan::interpolation::linear(C3).n_elem == 8);
        REQUIRE(arma::approx_equal(suanpan::interpolation::linear(C3), suanpan::interpolation::linear(-.3, .4, .5), "absdiff", 1E-14));
    }

    SECTION("Biquadratic and cubic") {
        REQUIRE(suanpan::interpolation::quadratic(.3, -.4).n_elem == 9);
        REQUIRE(suanpan::interpolation::cubic(.3, -.4).n_elem == 10);
    }
}

TEST_CASE("Quad Shape Functions", "[Utility][Utility.Shape]") {
    for(const auto num_node : {4u, 5u, 6u, 7u, 8u}) check_quad(num_node);
}

TEST_CASE("Hex Shape Functions", "[Utility][Utility.Shape]") {
    for(const auto num_node : {8u, 20u}) {
        const auto coordinate = suanpan::geometry::hex_node(num_node);

        for(auto I{0u}; I < num_node; ++I) {
            const vec point = coordinate.row(I).t();
            check_nodal_basis(I, num_node, suanpan::shape::cube<order_t::FUNCTION>(point, num_node));
        }

        for(const auto& point : {vec{-.2, .3, -.4}, vec{.5, -.1, .7}}) {
            const auto value = suanpan::shape::cube<order_t::FUNCTION>(point, num_node);
            REQUIRE(value.is_finite());
            REQUIRE(arma::accu(value) == Approx(1.).margin(1E-12));

            const auto grad = suanpan::shape::cube<order_t::DERIVATIVE>(point, num_node);
            constexpr double h = 1E-6;
            for(auto D{0u}; D < 3u; ++D) {
                vec p = point, m = point;
                p(D) += h;
                m(D) -= h;
                const rowvec fd = (suanpan::shape::cube<order_t::FUNCTION>(p, num_node) - suanpan::shape::cube<order_t::FUNCTION>(m, num_node)) / (2. * h);
                for(auto J{0u}; J < num_node; ++J) REQUIRE(grad(D, J) == Approx(fd(J)).margin(1E-5));
            }
        }
    }
}

TEST_CASE("Truss Shape Functions", "[Utility][Utility.Shape]") {
    SECTION("Two nodes") {
        check_nodal_basis(0, 2, suanpan::shape::truss<order_t::FUNCTION>(-1.));
        check_nodal_basis(1, 2, suanpan::shape::truss<order_t::FUNCTION>(1.));

        const auto grad = suanpan::shape::truss<order_t::DERIVATIVE>(.3);
        REQUIRE(grad(0, 0) == Approx(-.5));
        REQUIRE(grad(0, 1) == Approx(.5));
    }

    SECTION("Three nodes") {
        check_nodal_basis(0, 3, suanpan::shape::truss<order_t::FUNCTION>(-1., 3));
        check_nodal_basis(1, 3, suanpan::shape::truss<order_t::FUNCTION>(0., 3));
        check_nodal_basis(2, 3, suanpan::shape::truss<order_t::FUNCTION>(1., 3));

        constexpr double h = 1E-6;
        for(const auto x : {-0.6, 0., 0.5}) {
            const auto grad = suanpan::shape::truss<order_t::DERIVATIVE>(x, 3);
            const rowvec fd = (suanpan::shape::truss<order_t::FUNCTION>(x + h, 3) - suanpan::shape::truss<order_t::FUNCTION>(x - h, 3)) / (2. * h);
            for(auto J{0u}; J < 3u; ++J) REQUIRE(grad(0, J) == Approx(fd(J)).margin(1E-5));
        }
    }
}

TEST_CASE("Beam Shape Functions", "[Utility][Utility.Shape]") {
    constexpr double length = 2.5;

    SECTION("Nodal values") {
        REQUIRE(arma::approx_equal(suanpan::shape::beam<order_t::FUNCTION>(-1., length), Col<double>{1., 0., 0., 0.}, "absdiff", 1E-12));
        REQUIRE(arma::approx_equal(suanpan::shape::beam<order_t::FUNCTION>(1., length), Col<double>{0., 0., 1., 0.}, "absdiff", 1E-12));
    }

    SECTION("Derivatives") {
        constexpr double h = 1E-6;
        for(const auto x : {-1., -.4, 0., .7, 1.}) {
            const auto grad = suanpan::shape::beam<order_t::DERIVATIVE>(x, length);
            const Col<double> fd = (suanpan::shape::beam<order_t::FUNCTION>(x + h, length) - suanpan::shape::beam<order_t::FUNCTION>(x - h, length)) / (2. * h);
            for(auto I{0u}; I < 4u; ++I) REQUIRE(grad(I) == Approx(fd(I)).margin(1E-5));
        }
    }

    SECTION("Nodal slopes") {
        const auto start = suanpan::shape::beam<order_t::DERIVATIVE>(-1., length);
        const auto end = suanpan::shape::beam<order_t::DERIVATIVE>(1., length);
        REQUIRE(start(1) == Approx(.5 * length));
        REQUIRE(end(3) == Approx(.5 * length));
    }
}

TEST_CASE("Quad and Hexahedron Extrapolation", "[Utility][Utility.Shape]") {
    SECTION("Bilinear") {
        const auto a = 1. / std::sqrt(3.);

        mat ip(4, 2);
        ip.row(0) = rowvec{-a, -a};
        ip.row(1) = rowvec{a, -a};
        ip.row(2) = rowvec{a, a};
        ip.row(3) = rowvec{-a, a};

        const auto field = [](const double x, const double y, const unsigned index) { return static_cast<double>(index + 1) + (index + 1) * x - static_cast<double>(index) * y + (index + 2) * x * y; };

        mat data(6, 4);
        for(auto I{0u}; I < ip.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), static_cast<unsigned>(J));

        const auto result = suanpan::extrapolation::quad(ip, data, 8, 1);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 8);
        REQUIRE(result.is_finite());

        const auto nodes = suanpan::geometry::quad_node(8);
        for(auto I{0u}; I < nodes.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), static_cast<unsigned>(J))).margin(1E-10));
    }

    SECTION("Serendipity node sets") {
        const auto a = 1. / std::sqrt(3.);

        mat ip(4, 2);
        ip.row(0) = rowvec{-a, -a};
        ip.row(1) = rowvec{a, -a};
        ip.row(2) = rowvec{a, a};
        ip.row(3) = rowvec{-a, a};

        const auto field = [](const double x, const double y, const unsigned index) { return static_cast<double>(index + 1) + (index + 1) * x - static_cast<double>(index) * y + (index + 2) * x * y; };

        mat data(6, 4);
        for(auto I{0u}; I < ip.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), static_cast<unsigned>(J));

        for(const auto num_node : {5u, 6u, 7u}) {
            const auto result = suanpan::extrapolation::quad(ip, data, num_node, 1);
            REQUIRE(result.n_rows == 6);
            REQUIRE(result.n_cols == num_node);
            REQUIRE(result.is_finite());

            const auto nodes = suanpan::geometry::quad_node(num_node);
            for(auto I{0u}; I < nodes.n_rows; ++I)
                for(auto J{0u}; J < 6u; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), static_cast<unsigned>(J))).margin(1E-10));
        }
    }

    SECTION("Biquadratic") {
        const IntegrationPlan plan(2, 3, IntegrationPlan::Type::GAUSS);

        mat ip(plan.n_rows, 2);
        for(auto I{0u}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
        }

        const auto field = [](const double x, const double y, const unsigned index) { return static_cast<double>(index + 1) + x + (index + 1) * y + x * x + 2. * x * y + y * y + static_cast<double>(index) * x * x * y + x * y * y + (index + 1) * x * x * y * y; };

        mat data(6, plan.n_rows);
        for(auto I{0u}; I < ip.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), static_cast<unsigned>(J));

        const auto result = suanpan::extrapolation::quad(ip, data, 8, 2);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 8);
        REQUIRE(result.is_finite());

        const auto nodes = suanpan::geometry::quad_node(8);
        for(auto I{0u}; I < nodes.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), static_cast<unsigned>(J))).margin(1E-10));
    }

    SECTION("Reduced rule") {
        const IntegrationPlan plan(2, 1, IntegrationPlan::Type::GAUSS);

        mat ip(plan.n_rows, 2);
        for(auto I{0u}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
        }

        mat data(6, plan.n_rows, fill::ones);

        const auto result = suanpan::extrapolation::quad(ip, data, 4, 2);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 4);
        REQUIRE(result.is_finite());
        REQUIRE(approx_equal(result, mat(6, 4, fill::ones), "absdiff", 1E-12));
    }

    SECTION("Trilinear") {
        mat ip(8, 3);
        const IntegrationPlan plan(3, 2, IntegrationPlan::Type::GAUSS);
        for(auto I{0u}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
            ip(I, 2) = plan(I, 2);
        }

        const auto field = [](const double x, const double y, const double z, const unsigned index) {
            return 1. + x + 2. * y + 3. * z + x * y + y * z + z * x + (index + 1) * x * y * z;
        };

        mat data(6, ip.n_rows);
        for(auto I{0u}; I < ip.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), ip(I, 2), static_cast<unsigned>(J));

        const auto result = suanpan::extrapolation::hex<8>(ip, data);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 8);
        REQUIRE(result.is_finite());

        const auto nodes = suanpan::geometry::hex_node();
        for(auto I{0u}; I < nodes.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), nodes(I, 2), static_cast<unsigned>(J))).margin(1E-10));
    }
}

TEST_CASE("Triangle Extrapolation", "[Utility][Utility.Shape]") {
    SECTION("Quadratic recovery from six interior points") {
        mat node(3, 2);
        node.row(0) = rowvec{0., 0.};
        node.row(1) = rowvec{2., 0.};
        node.row(2) = rowvec{0., 3.};

        const mat reference{{.1, .1}, {.6, .1}, {.1, .6}, {.2, .2}, {.35, .2}, {.2, .35}};

        mat ip(reference.n_rows, 2);
        for(auto I{0u}; I < reference.n_rows; ++I) {
            ip(I, 0) = 2. * reference(I, 0);
            ip(I, 1) = 3. * reference(I, 1);
        }

        const auto field = [](const double x, const double y, const unsigned index) { return 1. + (index + 1) * x - static_cast<double>(index) * y + x * x + 2. * x * y - y * y; };

        mat data(6, ip.n_rows);
        for(auto I{0u}; I < ip.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), static_cast<unsigned>(J));

        const auto result = suanpan::extrapolation::triangle(ip, data, node);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 3);
        REQUIRE(result.is_finite());

        for(auto I{0u}; I < node.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) REQUIRE(result(J, I) == Approx(field(node(I, 0), node(I, 1), static_cast<unsigned>(J))).margin(1E-10));
    }

    SECTION("Constant recovery from a single centroid point") {
        mat node(3, 2);
        node.row(0) = rowvec{0., 0.};
        node.row(1) = rowvec{1., 0.};
        node.row(2) = rowvec{0., 1.};

        mat ip(1, 2);
        ip.row(0) = rowvec{1. / 3., 1. / 3.};

        const vec sample = arma::regspace(1., 6.);
        mat data(6, 1);
        data.col(0) = sample;

        const auto result = suanpan::extrapolation::triangle(ip, data, node);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 3);
        REQUIRE(result.is_finite());
        for(auto I{0u}; I < node.n_rows; ++I) REQUIRE(approx_equal(result.col(I), sample, "absdiff", 1E-12));
    }
}

TEST_CASE("Serendipity Extrapolation", "[Utility][Utility.Shape]") {
    SECTION("Trilinear recovery from a reduced rule") {
        const IntegrationPlan plan(3, 2, IntegrationPlan::Type::GAUSS);

        mat ip(plan.n_rows, 3);
        for(auto I{0u}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
            ip(I, 2) = plan(I, 2);
        }

        const auto field = [](const double x, const double y, const double z, const unsigned index) {
            return 1. + (index + 1) * x - static_cast<double>(index) * y + 2. * z + x * y + y * z + z * x + (index + 1) * x * y * z;
        };

        mat data(6, ip.n_rows);
        for(auto I{0u}; I < ip.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), ip(I, 2), static_cast<unsigned>(J));

        const auto result = suanpan::extrapolation::hex<20>(ip, data);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 20);
        REQUIRE(result.is_finite());

        const auto nodes = suanpan::geometry::hex_node(20);
        for(auto I{0u}; I < nodes.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), nodes(I, 2), static_cast<unsigned>(J))).margin(1E-10));
    }

    SECTION("Trilinear recovery from the fourteen-point Irons rule") {
        const IntegrationPlan plan(3, 3, IntegrationPlan::Type::IRONS);

        mat ip(plan.n_rows, 3);
        for(auto I{0u}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
            ip(I, 2) = plan(I, 2);
        }

        const auto field = [](const double x, const double y, const double z, const unsigned index) {
            return 1. + (index + 1) * x - static_cast<double>(index) * y + 2. * z + x * y + y * z + z * x + (index + 1) * x * y * z;
        };

        mat data(6, ip.n_rows);
        for(auto I{0u}; I < ip.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) data(J, I) = field(ip(I, 0), ip(I, 1), ip(I, 2), static_cast<unsigned>(J));

        const auto result = suanpan::extrapolation::hex<20>(ip, data);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 20);
        REQUIRE(result.is_finite());

        const auto nodes = suanpan::geometry::hex_node(20);
        for(auto I{0u}; I < nodes.n_rows; ++I)
            for(auto J{0u}; J < 6u; ++J) REQUIRE(result(J, I) == Approx(field(nodes(I, 0), nodes(I, 1), nodes(I, 2), static_cast<unsigned>(J))).margin(1E-10));
    }

    SECTION("Serendipity recovery from a twenty-seven point rule") {
        const IntegrationPlan plan(3, 3, IntegrationPlan::Type::GAUSS);

        mat ip(plan.n_rows, 3);
        for(auto I{0u}; I < plan.n_rows; ++I) {
            ip(I, 0) = plan(I, 0);
            ip(I, 1) = plan(I, 1);
            ip(I, 2) = plan(I, 2);
        }

        const mat A_ip = suanpan::interpolation::hex<20>(ip);
        const vec coefficient = arma::regspace(1., 20.) / 20.;
        const vec nodal = suanpan::interpolation::hex<20>(suanpan::geometry::hex_node(20)) * coefficient;

        mat data(6, ip.n_rows);
        for(auto J{0u}, K{1u}; J < 6u; ++J, ++K) data.row(J) = (A_ip * coefficient * K).t();

        const auto result = suanpan::extrapolation::hex<20>(ip, data);
        REQUIRE(result.n_rows == 6);
        REQUIRE(result.n_cols == 20);
        REQUIRE(result.is_finite());

        for(auto J{0u}, K{1u}; J < 6u; ++J, ++K) REQUIRE(approx_equal(result.row(J).t(), nodal * K, "absdiff", 1E-10));
    }
}
