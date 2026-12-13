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

#include <Toolbox/utility.h>
#include <sstream>

using namespace suanpan;

TEST_CASE("Binomial Known Values", "[Utility][Utility.Numeric]") {
    REQUIRE(165 == suanpan::binomial(11, 3));
    REQUIRE(6435 == suanpan::binomial(15, 7));
    REQUIRE(455 == suanpan::binomial(15, 3));
    REQUIRE(126 == suanpan::binomial(9, 4));
    REQUIRE(220 == suanpan::binomial(12, 3));
}

TEST_CASE("Binomial Edge Cases", "[Utility][Utility.Numeric]") {
    REQUIRE(1 == suanpan::binomial(0, 0));
    REQUIRE(1 == suanpan::binomial(10, 0));
    REQUIRE(1 == suanpan::binomial(10, 10));
    REQUIRE(10 == suanpan::binomial(10, 1));
    // symmetry: C(n,k) == C(n,n-k)
    REQUIRE(suanpan::binomial(10, 2) == suanpan::binomial(10, 8));
    // pascal triangle row 5: 1 5 10 10 5 1
    REQUIRE(5 == suanpan::binomial(5, 1));
    REQUIRE(10 == suanpan::binomial(5, 2));
    REQUIRE(10 == suanpan::binomial(5, 3));
    REQUIRE(5 == suanpan::binomial(5, 4));
}

TEST_CASE("Sign Function", "[Utility][Utility.Numeric]") {
    REQUIRE(Approx(1) == suanpan::sign(std::numeric_limits<double>::epsilon()));
    REQUIRE(Approx(-1) == suanpan::sign(-std::numeric_limits<double>::epsilon()));
    REQUIRE(Approx(0) == suanpan::sign(0));
    REQUIRE(1 == suanpan::sign(42));
    REQUIRE(-1 == suanpan::sign(-3));
    REQUIRE(1 == suanpan::sign(3.14));
    REQUIRE(-1 == suanpan::sign(-2.71));
    REQUIRE(Approx(0) == suanpan::sign(0.));
}

TEST_CASE("Clamp Bounds", "[Utility][Utility.Numeric]") {
    REQUIRE(Approx(2.) == suanpan::clamp(5., 0., 2.));
    REQUIRE(Approx(0.) == suanpan::clamp(-5., 0., 2.));
    REQUIRE(Approx(1.5) == suanpan::clamp(1.5, 0., 2.));
    // arguments may be out of order
    REQUIRE(Approx(2.) == suanpan::clamp(5., 2., 0.));
    REQUIRE(Approx(0.) == suanpan::clamp(-5., 2., 0.));
    // clamp with explicit test/bound ranges
    // value within (low_test, high_test) is passed through unchanged
    REQUIRE(Approx(.5) == suanpan::clamp(.5, .2, .8, 1., 2.));
    // value above high_test maps to high_bound
    REQUIRE(Approx(2.) == suanpan::clamp(.9, .2, .8, 1., 2.));
    // value below low_test maps to low_bound
    REQUIRE(Approx(1.) == suanpan::clamp(.1, .2, .8, 1., 2.));
}

TEST_CASE("Clamp To Unit Interval", "[Utility][Utility.Numeric]") {
    REQUIRE(Approx(0.) == suanpan::clamp_unit<double>(-.5));
    REQUIRE(Approx(1.) == suanpan::clamp_unit<double>(1.5));
    REQUIRE(Approx(.5) == suanpan::clamp_unit<double>(.5));
    REQUIRE(Approx(0.) == suanpan::clamp_unit(0.));
}

TEST_CASE("Approximate Equality", "[Utility][Utility.Numeric]") {
    REQUIRE(suanpan::approx_equal(1., 1. + 1E-16));
    REQUIRE(!suanpan::approx_equal(1., 1. + 1E-3));
    REQUIRE(suanpan::approx_equal(0., 0.));
    // within ulp tolerance for large magnitudes
    REQUIRE(suanpan::approx_equal(1000., 1000. + 1E-13, 100));
    REQUIRE(!suanpan::approx_equal(1., 2.));
}

TEST_CASE("Middle Element", "[Utility][Utility.Numeric]") {
    REQUIRE(2 == suanpan::middle(std::vector<int>{1, 2, 3}));
    REQUIRE(3 == suanpan::middle(std::vector<int>{1, 2, 3, 4})); // element at size/2 index
    REQUIRE(5 == suanpan::middle(std::vector<double>{1., 5., 9.}));
}

TEST_CASE("String Case Conversion", "[Utility][Utility.String]") {
    REQUIRE('A' == suanpan::to_upper('a'));
    REQUIRE('A' == suanpan::to_upper('A'));
    REQUIRE('z' == suanpan::to_lower('Z'));
    REQUIRE('z' == suanpan::to_lower('z'));

    std::string s = "AbC dEf";
    to_upper(s);
    REQUIRE("ABC DEF" == s);
    to_lower(s);
    REQUIRE("abc def" == s);

    REQUIRE("ABC" == suanpan::to_upper(std::string("abc")));
    REQUIRE("abc" == suanpan::to_lower(std::string("ABC")));
}

TEST_CASE("Unique Elements", "[Utility][Utility.Algorithm]") {
    auto v = std::vector{3, 1, 2, 2, 3, 1, 4};
    const auto& r = suanpan::unique(v);
    REQUIRE(v.size() == 4);
    REQUIRE(r.size() == 4);
    REQUIRE(v[0] == 1);
    REQUIRE(v[1] == 2);
    REQUIRE(v[2] == 3);
    REQUIRE(v[3] == 4);
}

TEST_CASE("Maximum Element", "[Utility][Utility.Algorithm]") {
    std::vector v{1, 5, 3, 9, 2};
    REQUIRE(9 == *suanpan::max_element(v.begin(), v.end()));
    std::vector w{1.1, .5, 2.2};
    REQUIRE(Approx(2.2) == *suanpan::max_element(w.begin(), w.end()));
}

TEST_CASE("Parallel Predicate Queries", "[Utility][Utility.Algorithm]") {
    std::vector v{2, 4, 6, 8};
    REQUIRE(suanpan::all_of(v, [](const int i) { return i % 2 == 0; }));
    REQUIRE(!suanpan::all_of(v, [](const int i) { return i > 4; }));
    REQUIRE(suanpan::none_of(v, [](const int i) { return i % 2 == 1; }));
    REQUIRE(!suanpan::none_of(v, [](const int i) { return i > 4; }));
    REQUIRE(suanpan::any_of(v, [](const int i) { return i == 8; }));
    REQUIRE(!suanpan::any_of(v, [](const int i) { return i == 9; }));
}

TEST_CASE("Parallel For Each", "[Utility][Utility.Algorithm]") {
    std::vector v(10, 0);
    for_each(static_cast<uword>(v.size()), [&](const uword I) { ++v[I]; });
    for(const auto X : v) REQUIRE(1 == X);

    std::vector w(5, 0);
    for_each(1u, 5u, [&](const uword I) { ++w[I]; });
    REQUIRE(0 == w[0]);
    for(auto I = 1u; I < 5u; ++I) REQUIRE(1 == w[I]);
}

TEST_CASE("Parallel Invoke", "[Utility][Utility.Algorithm]") {
    std::vector<int> values(4, 0);

    suanpan::parallel_invoke(
        [&] { values[0] = 1; },
        [&] { values[1] = 2; },
        [&] { values[2] = 3; },
        [&] { values[3] = 4; }
    );

    for(auto I{0u}; I < values.size(); ++I) REQUIRE(static_cast<int>(I) + 1 == values[I]);
}

TEST_CASE("Hacker Mutates Const Reference", "[Utility][Utility.Core]") {
    auto value = 42;
    const auto& cref = value;
    hacker(cref) = 43;
    REQUIRE(43 == value);

    auto ptr = new int(3);
    const auto& cpref = ptr;
    const auto original = ptr;
    hacker(cpref) = new int(5);
    REQUIRE(5 == *ptr);
    delete original;
    delete ptr;
}

TEST_CASE("Get Input Scalars", "[Utility][Utility.Input]") {
    std::istringstream stream("1 2 3");
    double a{}, b{}, c{};
    REQUIRE(get_input(stream, a, b, c));
    REQUIRE(Approx(1) == a);
    REQUIRE(Approx(2) == b);
    REQUIRE(Approx(3) == c);
}

TEST_CASE("Get Input Vector", "[Utility][Utility.Input]") {
    std::istringstream stream("1 2 3");
    vec out(3, fill::none);
    REQUIRE(get_input(stream, out));
    REQUIRE(Approx(1) == out(0));
    REQUIRE(Approx(2) == out(1));
    REQUIRE(Approx(3) == out(2));
}

TEST_CASE("Get Input Tuple", "[Utility][Utility.Input]") {
    std::istringstream stream("1 2.5 x");
    std::tuple<int, double, std::string> out;
    REQUIRE(get_input(stream, out));
    REQUIRE(1 == std::get<0>(out));
    REQUIRE(Approx(2.5) == std::get<1>(out));
    REQUIRE("x" == std::get<2>(out));
}

TEST_CASE("Get Remaining Values", "[Utility][Utility.Input]") {
    std::istringstream stream("1 2 3 4");
    const auto v = get_remaining<int>(stream);
    REQUIRE(4 == v.size());
    REQUIRE(1 == v[0]);
    REQUIRE(4 == v[3]);
}

TEST_CASE("Get Remaining Values As Set", "[Utility][Utility.Input]") {
    std::istringstream stream("3 1 2 3 1");
    const auto s = get_remaining_as_set<int>(stream);
    REQUIRE(3 == s.size());
    REQUIRE(1 == *s.begin());
    REQUIRE(3 == *s.rbegin());
}

TEST_CASE("Get Input From Templated Stream", "[Utility][Utility.Input]") {
    std::istringstream stream("7");
    REQUIRE(7 == get_input<int>(stream));
}

TEST_CASE("Get Remaining Values With Multiple Types", "[Utility][Utility.Input]") {
    // number of columns in each vector must match
    std::istringstream stream("1 2\n3 4\n5 6");
    const auto [ints, doubles] = get_remaining<int, double>(stream);
    REQUIRE(3 == ints.size());
    REQUIRE(3 == doubles.size());
    REQUIRE(1 == ints[0]);
    REQUIRE(4 == doubles[1]);
}

TEST_CASE("Get Remaining Values As Tuples", "[Utility][Utility.Input]") {
    std::istringstream stream("1 2\n3 4");
    const auto v = get_remaining_as_tuple<int, double>(stream);
    REQUIRE(2 == v.size());
    REQUIRE(3 == std::get<0>(v[1]));
    REQUIRE(Approx(4) == std::get<1>(v[1]));
}

TEST_CASE("Ignore Leading Whitespace", "[Utility][Utility.Input]") {
    std::istringstream stream("   \t\tabc");
    ignore_whitespace(stream);
    REQUIRE('a' == stream.peek());
}

TEST_CASE("Get Remaining String", "[Utility][Utility.Input]") {
    std::istringstream stream("  hello world ");
    const auto s = get_remaining(stream);
    REQUIRE("hello world " == s);
}

TEST_CASE("Get Optional Input", "[Utility][Utility.Input]") {
    std::istringstream stream("1 2");
    double a{}, b{}, c{};
    REQUIRE(get_optional_input(stream, a, b, c));
    REQUIRE(Approx(1) == a);
    REQUIRE(Approx(2) == b);
    REQUIRE(Approx(0) == c);

    std::istringstream stream2("5");
    double d{};
    REQUIRE(get_optional_input(stream2, d));
    REQUIRE(Approx(5) == d);
    REQUIRE(stream2.eof());
}

TEST_CASE("Case Insensitive Equality", "[Utility][Utility.String]") {
    REQUIRE(is_equal('a', 'A'));
    REQUIRE(is_equal('a', 'a'));
    REQUIRE(!is_equal('a', 'b'));
    // int-vs-char overload: numeric code of 'a' (97) equals 'A' case-insensitively
    REQUIRE(is_equal(static_cast<int>('a'), 'A'));
    REQUIRE(!is_equal(static_cast<int>('a'), 'B'));
    REQUIRE(is_equal(std::string_view("Hello"), std::string_view("hELLo")));
    REQUIRE(!is_equal(std::string_view("Hello"), std::string_view("World")));
}

TEST_CASE("Case Insensitive Equality Against Any", "[Utility][Utility.String]") {
    REQUIRE(is_equal_any(std::string_view("X"), "x", "y"));
    REQUIRE(!is_equal_any(std::string_view("Z"), "x", "y"));
}

TEST_CASE("Prefix Matching", "[Utility][Utility.String]") {
    REQUIRE(if_startswith("suanPan", "suan"));
    REQUIRE(if_startswith("suanPan", "SUAN"));
    REQUIRE(!if_startswith("suanPan", "pan"));
    REQUIRE(!if_startswith("ab", "abc"));
}

TEST_CASE("Substring Matching", "[Utility][Utility.String]") {
    REQUIRE(if_contain(std::string("hello world"), "world"));
    REQUIRE(if_contain(std::string("hello world"), std::string("lo wo")));
    REQUIRE(!if_contain(std::string("hello"), "world"));
}

TEST_CASE("Boolean String Parsing", "[Utility][Utility.String]") {
    for(const std::vector<std::string> truthy{"On", "True", "T", "1", "Yes", "Y", "yes", "tRuE"}; const auto& s : truthy) REQUIRE(is_true(s));

    for(const std::vector<std::string> falsy{"Off", "False", "F", "0", "No", "N", "no", "fAlSe"}; const auto& s : falsy) REQUIRE(is_false(s));

    REQUIRE(!is_true("Maybe"));
    REQUIRE(!is_false("Maybe"));
}

TEST_CASE("Integer String Parsing", "[Utility][Utility.String]") {
    REQUIRE(is_integer("0"));
    REQUIRE(is_integer("12345"));
    REQUIRE(!is_integer(""));
    REQUIRE(!is_integer("12a"));
    REQUIRE(!is_integer("1.5"));
    REQUIRE(!is_integer("-1"));
}

TEST_CASE("Perturbation Range", "[Utility][Utility.Numeric]") {
    // perturb scales by 1 + randu * fraction, so the result must remain within the expected band
    for(auto I = 0; I < 100; ++I) {
        const auto p = perturb(10., .01);
        REQUIRE(p >= 10.);
        REQUIRE(p <= 10. + 10. * .01);
        REQUIRE(Approx(10.).margin(0.11) == p);
    }
}
