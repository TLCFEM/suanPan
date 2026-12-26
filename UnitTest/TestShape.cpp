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

#include <Toolbox/shape.h>

TEST_CASE("Shoelace Polygon Area", "[Utility][Utility.Shape]") {
    const mat C{{3, 4}, {5, 6}, {9, 5}, {12, 8}, {5, 11}};

    REQUIRE(Approx(30) == suanpan::geometry::shoelace(C));
}

namespace {
    mat quad_node_coordinate(const unsigned num_node) {
        mat C(num_node, 2);

        C.row(0) = rowvec{-1., -1.};
        C.row(1) = rowvec{1., -1.};
        C.row(2) = rowvec{1., 1.};
        C.row(3) = rowvec{-1., 1.};
        if(num_node > 4) C.row(4) = rowvec{0., -1.};
        if(num_node > 5) C.row(5) = rowvec{1., 0.};
        if(num_node > 6) C.row(6) = rowvec{0., 1.};
        if(num_node > 7) C.row(7) = rowvec{-1., 0.};

        return C;
    }

    mat hex_node_coordinate(const unsigned num_node) {
        mat C(num_node, 3);

        C.row(0) = rowvec{-1., -1., -1.};
        C.row(1) = rowvec{1., -1., -1.};
        C.row(2) = rowvec{1., 1., -1.};
        C.row(3) = rowvec{-1., 1., -1.};
        C.row(4) = rowvec{-1., -1., 1.};
        C.row(5) = rowvec{1., -1., 1.};
        C.row(6) = rowvec{1., 1., 1.};
        C.row(7) = rowvec{-1., 1., 1.};

        if(num_node > 8) {
            C.row(8) = rowvec{0., -1., -1.};
            C.row(9) = rowvec{1., 0., -1.};
            C.row(10) = rowvec{0., 1., -1.};
            C.row(11) = rowvec{-1., 0., -1.};
            C.row(12) = rowvec{0., -1., 1.};
            C.row(13) = rowvec{1., 0., 1.};
            C.row(14) = rowvec{0., 1., 1.};
            C.row(15) = rowvec{-1., 0., 1.};
            C.row(16) = rowvec{-1., -1., 0.};
            C.row(17) = rowvec{1., -1., 0.};
            C.row(18) = rowvec{1., 1., 0.};
            C.row(19) = rowvec{-1., 1., 0.};
        }

        return C;
    }

    void check_nodal_basis(const unsigned node, const unsigned num_node, const mat& value) {
        REQUIRE(value.n_rows == 1);
        REQUIRE(value.n_cols == num_node);

        for(uword J{0}; J < num_node; ++J) REQUIRE(value(0, J) == Approx(node == J ? 1. : 0.).margin(1E-12));
    }

    void check_quad(const unsigned num_node) {
        const auto coordinate = quad_node_coordinate(num_node);

        for(uword I{0}; I < num_node; ++I) {
            const vec point = coordinate.row(I).t();
            check_nodal_basis(I, num_node, suanpan::shape::quad(point, 0, num_node));
        }

        for(const auto& point : {vec{-.3, .4}, vec{.2, -.6}, vec{.8, .7}}) {
            const auto value = suanpan::shape::quad(point, 0, num_node);
            REQUIRE(value.is_finite());
            REQUIRE(arma::accu(value) == Approx(1.).margin(1E-12));

            const auto grad = suanpan::shape::quad(point, 1, num_node);
            constexpr double h = 1E-6;
            for(unsigned D{0}; D < 2; ++D) {
                vec p = point, m = point;
                p(D) += h;
                m(D) -= h;
                const rowvec fd = (suanpan::shape::quad(p, 0, num_node) - suanpan::shape::quad(m, 0, num_node)) / (2. * h);
                for(uword J{0}; J < num_node; ++J) REQUIRE(grad(D, J) == Approx(fd(J)).margin(1E-5));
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
        const auto coordinate = hex_node_coordinate(num_node);

        for(uword I{0}; I < num_node; ++I) {
            const vec point = coordinate.row(I).t();
            check_nodal_basis(I, num_node, suanpan::shape::cube(point, 0, num_node));
        }

        for(const auto& point : {vec{-.2, .3, -.4}, vec{.5, -.1, .7}}) {
            const auto value = suanpan::shape::cube(point, 0, num_node);
            REQUIRE(value.is_finite());
            REQUIRE(arma::accu(value) == Approx(1.).margin(1E-12));

            const auto grad = suanpan::shape::cube(point, 1, num_node);
            constexpr double h = 1E-6;
            for(unsigned D{0}; D < 3; ++D) {
                vec p = point, m = point;
                p(D) += h;
                m(D) -= h;
                const rowvec fd = (suanpan::shape::cube(p, 0, num_node) - suanpan::shape::cube(m, 0, num_node)) / (2. * h);
                for(uword J{0}; J < num_node; ++J) REQUIRE(grad(D, J) == Approx(fd(J)).margin(1E-5));
            }
        }
    }
}

TEST_CASE("Truss Shape Functions", "[Utility][Utility.Shape]") {
    SECTION("Two nodes") {
        check_nodal_basis(0, 2, suanpan::shape::truss(-1., 0));
        check_nodal_basis(1, 2, suanpan::shape::truss(1., 0));

        const auto grad = suanpan::shape::truss(.3, 1);
        REQUIRE(grad(0, 0) == Approx(-.5));
        REQUIRE(grad(0, 1) == Approx(.5));
    }

    SECTION("Three nodes") {
        check_nodal_basis(0, 3, suanpan::shape::truss(-1., 0, 3));
        check_nodal_basis(1, 3, suanpan::shape::truss(0., 0, 3));
        check_nodal_basis(2, 3, suanpan::shape::truss(1., 0, 3));

        constexpr double h = 1E-6;
        for(const auto x : {-0.6, 0., 0.5}) {
            const auto grad = suanpan::shape::truss(x, 1, 3);
            const rowvec fd = (suanpan::shape::truss(x + h, 0, 3) - suanpan::shape::truss(x - h, 0, 3)) / (2. * h);
            for(uword J{0}; J < 3; ++J) REQUIRE(grad(0, J) == Approx(fd(J)).margin(1E-5));
        }
    }
}

TEST_CASE("Beam Shape Functions", "[Utility][Utility.Shape]") {
    constexpr double length = 2.5;

    SECTION("Nodal values") {
        REQUIRE(arma::approx_equal(suanpan::shape::beam(-1., 0, length), Col<double>{1., 0., 0., 0.}, "absdiff", 1E-12));
        REQUIRE(arma::approx_equal(suanpan::shape::beam(1., 0, length), Col<double>{0., 0., 1., 0.}, "absdiff", 1E-12));
    }

    SECTION("Derivatives") {
        constexpr double h = 1E-6;
        for(const auto x : {-1., -.4, 0., .7, 1.}) {
            const auto grad = suanpan::shape::beam(x, 1, length);
            const Col<double> fd = (suanpan::shape::beam(x + h, 0, length) - suanpan::shape::beam(x - h, 0, length)) / (2. * h);
            for(uword I{0}; I < 4; ++I) REQUIRE(grad(I) == Approx(fd(I)).margin(1E-5));
        }
    }

    SECTION("Nodal slopes") {
        const auto start = suanpan::shape::beam(-1., 1, length);
        const auto end = suanpan::shape::beam(1., 1, length);
        REQUIRE(start(1) == Approx(.5 * length));
        REQUIRE(end(3) == Approx(.5 * length));
    }
}
