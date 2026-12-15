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

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfree-nonheap-object"
#include "CatchHeader.h"

#include <Toolbox/Quaternion.hpp>

using namespace suanpan::math;

TEST_CASE("Quaternion Arithmetic", "[Utility][Utility.Quaternion]") {
    const Quaternion A(2., 3., 4., 5.);
    const Quaternion B(1., -2., 6., 3.);

    auto C = A + B;

    REQUIRE(Approx(3) == C.real());

    C = A * B;

    REQUIRE(Approx(-31) == C.real());
    REQUIRE(Approx(-19) == C.imag()(0));
    REQUIRE(Approx(-3) == C.imag()(1));
    REQUIRE(Approx(37) == C.imag()(2));

    C = B * A;

    REQUIRE(Approx(-31) == C.real());
    REQUIRE(Approx(17) == C.imag()(0));
    REQUIRE(Approx(35) == C.imag()(1));
    REQUIRE(Approx(-15) == C.imag()(2));

    C = B.inv() * B;

    const vec D(3, fill::randn);

    REQUIRE(norm(C * D - D) == Approx(0.));
}

TEST_CASE("Quaternion To Rotation Matrix", "[Utility][Utility.Quaternion]") {
    for(auto I = 0; I < 100; ++I) {
        Quaternion A(2., vec(4. * randu(3)));

        A.normalise();

        REQUIRE(A == suanpan::transform::to_quaternion(A.to_mat()));
    }
}

TEST_CASE("Zero Rotation Quaternion", "[Utility][Utility.Quaternion]") {
    const auto identity = suanpan::transform::to_quaternion(vec(3, fill::zeros));

    REQUIRE(Approx(1.) == identity.real());
    REQUIRE(Approx(0.) == norm(identity.imag()));
}

TEST_CASE("Quaternion To Rotation Vector", "[Utility][Utility.Quaternion]") {
    for(auto I = 0; I < 100; ++I) {
        Quaternion A(as_scalar(randn(1)), vec(randu(3)));

        A.normalise();

        REQUIRE(A == suanpan::transform::to_quaternion(A.to_pseudo()));
    }
}

TEST_CASE("Quaternion Rotation Vector Round-trip", "[Utility][Utility.Quaternion]") {
    for(auto I = 0; I < 100; ++I) {
        const auto A = suanpan::transform::to_quaternion(vec(3, fill::randn));

        const auto B = suanpan::transform::to_quaternion(suanpan::transform::to_pseudo(A.to_mat()));

        REQUIRE(norm((B.inv() * A).to_pseudo()) < 1E-10);
    }
}

TEST_CASE("Quaternion Subtraction", "[Utility][Utility.Quaternion]") {
    const Quaternion A(2., 3., 4., 5.);
    const Quaternion B(1., 2., 3., 4.);

    const auto C = A - B;
    REQUIRE(Approx(1.) == C.real());
    REQUIRE(Approx(1.) == C.imag()(0));
    REQUIRE(Approx(1.) == C.imag()(1));
    REQUIRE(Approx(1.) == C.imag()(2));

    const auto D = A - A;
    REQUIRE(Approx(0.) == D.norm());
}

TEST_CASE("Quaternion Division", "[Utility][Utility.Quaternion]") {
    const Quaternion A(2., 3., 4., 5.);
    const Quaternion B(1., -2., 6., 3.);

    // A / B == A * inv(B)
    const auto C = A / B;
    const auto D = A * B.inv();
    REQUIRE(Approx(C.real()).margin(1E-12) == D.real());
    REQUIRE(norm(C.imag() - D.imag()) == Approx(0.).margin(1E-12));

    // |A / B| == |A| / |B|
    REQUIRE(Approx(std::sqrt(C.norm())) == std::sqrt(A.norm()) / std::sqrt(B.norm()));

    const auto E = B / B;
    REQUIRE(Approx(1.) == E.real());
    REQUIRE(norm(E.imag()) == Approx(0.).margin(1E-12));
}

TEST_CASE("Quaternion Conjugate And Norm", "[Utility][Utility.Quaternion]") {
    const Quaternion A(1., 2., 3., 4.);

    const auto c = A.conj();
    REQUIRE(Approx(1.) == c.real());
    REQUIRE(Approx(-2.) == c.imag()(0));
    REQUIRE(Approx(-3.) == c.imag()(1));
    REQUIRE(Approx(-4.) == c.imag()(2));

    const auto h = A * A.conj();
    REQUIRE(Approx(1. + 4. + 9. + 16.) == h.real());
    REQUIRE(norm(h.imag()) == Approx(0.).margin(1E-12));
    REQUIRE(Approx(1. + 4. + 9. + 16.) == A.norm());
}

TEST_CASE("Quaternion Compound Assignment", "[Utility][Utility.Quaternion]") {
    Quaternion A(1., 2., 3., 4.);
    const Quaternion B(5., 6., 7., 8.);

    A += B;
    REQUIRE(Approx(6.) == A.real());
    A -= B;
    REQUIRE(Approx(1.) == A.real());

    A *= B;
    const auto expected = Quaternion(1., 2., 3., 4.) * B;
    REQUIRE(Approx(expected.real()) == A.real());
    REQUIRE(Approx(expected.imag()(0)) == A.imag()(0));

    A /= B;
    REQUIRE(Approx(1.).margin(1E-12) == A.real());
    REQUIRE(Approx(2.).margin(1E-12) == A.imag()(0));
}

TEST_CASE("Quaternion Unary Minus And Vector Rotation", "[Utility][Utility.Quaternion]") {
    const Quaternion A(1., 2., 3., 4.);
    const auto neg = -A;
    REQUIRE(Approx(-1.) == neg.real());

    // rotating a vector by unit quaternion preserves its length
    Quaternion Q(.5, vec{1., 0., 0.});
    Q.normalise();
    const vec v = {1., 2., 3.};
    const auto rotated = Q * v;
    REQUIRE(norm(rotated) == Approx(norm(v)).margin(1E-12));
}
#pragma GCC diagnostic pop
