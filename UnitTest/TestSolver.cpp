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

#include <Domain/MetaMat/SolverSetting.hpp>
#include <Toolbox/LBFGS.hpp>
#include <sstream>

using suanpan::math::LBFGS;

namespace {
    class Quadratic {
    public:
        [[nodiscard]] static vec evaluate_residual(const vec& x) { return square(x) - 1.; }

        [[nodiscard]] static mat evaluate_jacobian(const vec& x) { return diagmat(2. * x); }
    };
} // namespace

TEST_CASE("LBFGS Minimisation", "[Utility][Utility.Solver]") {
    Quadratic function;

    vec result{2., 3.};

    LBFGS().optimize(function, result);

    for(const auto I : result) REQUIRE_THAT(I, Catch::Matchers::WithinAbs(1., 100 * datum::eps));
}

TEST_CASE("LIS Default Option", "[Utility][Utility.Solver]") {
    SolverSetting<double> setting;

    std::istringstream empty;
    setting.set_lis_option(empty);

    REQUIRE(setting.option == SolverSetting<double>::default_lis_option);
    REQUIRE(setting.option.find("-i fgmres") != std::string::npos);
    REQUIRE(setting.option.find("-p ilut") != std::string::npos);
    REQUIRE(setting.option.find("-iluc_drop") != std::string::npos);
    REQUIRE(setting.option.find("-iluc_rate") != std::string::npos);
    REQUIRE(setting.option.find("-ilu_pivot_tol") != std::string::npos);
}

TEST_CASE("LIS Custom Option", "[Utility][Utility.Solver]") {
    SolverSetting<double> setting;

    std::istringstream custom{"-i bicgstab -p jacobi"};
    setting.set_lis_option(custom);

    REQUIRE(setting.option == "-i bicgstab -p jacobi");

    std::istringstream whitespace{"   \t"};
    setting.set_lis_option(whitespace);

    REQUIRE(setting.option == SolverSetting<double>::default_lis_option);
}

TEST_CASE("LIS Option Length Limit", "[Utility][Utility.Solver]") {
    SolverSetting<double> setting;

    std::string command{"-i fgmres -p ilut "};
    command.append(2048, 'x');

    std::istringstream long_command{command};
    setting.set_lis_option(long_command);

    REQUIRE(setting.option.length() <= 1024);
    REQUIRE(setting.option.starts_with("-i fgmres"));
}
