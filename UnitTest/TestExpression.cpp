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

#include <Toolbox/Expression.h>
#include <Toolbox/utility.h>

TEST_CASE("Variable List Split", "[Utility][Utility.Expression]") {
    for(const auto test_list = std::vector<std::string>{"x|y|d_z", "\"x|y|d_z\"", R"("x""y""d_z")"}; const auto& I : test_list) {
        const auto variable_list = suanpan::expression::split(I);

        REQUIRE(variable_list.size() == 3);
        REQUIRE(variable_list[0].first == "x");
        REQUIRE(variable_list[1].first == "y");
        REQUIRE(variable_list[2].first == "d_z");
    }
}

TEST_CASE("Scalar Expression Evaluation", "[Utility][Utility.Expression]") {
    const auto expression = std::make_unique<SimpleScalarExpression>(0, "x|y");

    REQUIRE(expression->compile("x^2+y^2+2*x*y") == true);

    mat test_data = randu(2, 100);

    suanpan::for_each(test_data.n_cols, [&](const uword I) {
        const auto expression_copy = expression->unique_copy();
        const auto &x = test_data(0, I), &y = test_data(1, I);
        const auto f = x * x + y * y + 2. * x * y;
        REQUIRE(expression_copy->evaluate(test_data.col(I)).at(0) == Approx(f));
        const auto df = 2. * (x + y);
        const auto gradient = expression_copy->gradient(test_data.col(I));
        for(uword J{0}; J < test_data.n_rows; ++J)
            REQUIRE(gradient(J) == Approx(df));
    });
}

TEST_CASE("Dot Expression Evaluation", "[Utility][Utility.Expression]") {
    const auto expression = std::make_unique<SimpleScalarExpression>(0, "x|2");

    REQUIRE(expression->compile("sum(x)") == true);

    mat test_data = randu(2, 100);

    suanpan::for_each(test_data.n_cols, [&](const uword I) {
        const auto expression_copy = expression->unique_copy();
        const auto &x = test_data(0, I), &y = test_data(1, I);
        const auto f = x + y;
        REQUIRE(expression_copy->evaluate(test_data.col(I)).at(0) == Approx(f));
        const auto gradient = expression_copy->gradient(test_data.col(I));
        for(uword J{0}; J < test_data.n_rows; ++J)
            REQUIRE(gradient(J) == Approx(1));
    });
}

TEST_CASE("Vector Expression Evaluation", "[Utility][Utility.Expression]") {
    const auto expression = std::make_unique<SimpleVectorExpression>(0, "x|3", "\"y|2\"");

    REQUIRE(expression->compile("y[0]:=x[0]+x[1]+x[2];y[1]:=x[0]*x[1]*x[2];") == true);

    mat test_data = randu(3, 100);

    suanpan::for_each(test_data.n_cols, [&](const uword I) {
        const auto expression_copy = expression->unique_copy();
        const auto f = expression_copy->evaluate(test_data.col(I));
        REQUIRE(f.at(0) == Approx(sum(test_data.col(I))));
        REQUIRE(f.at(1) == Approx(prod(test_data.col(I))));
    });
}

TEST_CASE("Expression Split Rejects Invalid Input", "[Utility][Utility.Expression]") {
    const auto r1 = suanpan::expression::split("x|y");
    REQUIRE(2 == r1.size());
    REQUIRE(1u == r1[0].second);
    REQUIRE(1u == r1[1].second);

    // a leading integer means an invalid expression
    REQUIRE(suanpan::expression::split("5|x").empty());
}
