#include "CatchHeader.h"

#include <Domain/MetaMat/SolverSetting.hpp>
#include <Toolbox/LBFGS.hpp>
#include <Toolbox/brent.hpp>
#include <Toolbox/ridders.hpp>
#include <sstream>

namespace {
    class Quadratic {
    public:
        [[nodiscard]] static vec evaluate_residual(const vec& x) { return square(x) - 1.; }

        [[nodiscard]] static mat evaluate_jacobian(const vec& x) { return diagmat(2. * x); }
    };
} // namespace

TEST_CASE("LBFGS Solver", "[Utility.Solver]") {
    Quadratic function;

    vec result{2., 3.};

    LBFGS().optimize(function, result);

    for(const auto I : result) REQUIRE_THAT(I, Catch::Matchers::WithinAbs(1., 100 * datum::eps));
}

TEST_CASE("Ridders Solver", "[Utility.Solver]") {
    auto fn = [](const double x) { return std::pow(x - 1., 3); };

    const auto root = ridders(fn, 0., fn(0.), 4., fn(4.), datum::eps);

    REQUIRE_THAT(fn(root), Catch::Matchers::WithinAbs(0., datum::eps));
}

TEST_CASE("Brent Solver", "[Utility.Solver]") {
    auto fn = [](const double x) { return std::pow(x - 1., 3); };

    const auto root = brent(fn, 0., 4., 1E-12);

    REQUIRE_THAT(fn(root), Catch::Matchers::WithinAbs(0., 1E-12));
}

TEST_CASE("LIS Default Option", "[Utility.Solver]") {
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

TEST_CASE("LIS Custom Option", "[Utility.Solver]") {
    SolverSetting<double> setting;

    std::istringstream custom{"-i bicgstab -p jacobi"};
    setting.set_lis_option(custom);

    REQUIRE(setting.option == "-i bicgstab -p jacobi");

    std::istringstream whitespace{"   \t"};
    setting.set_lis_option(whitespace);

    REQUIRE(setting.option == SolverSetting<double>::default_lis_option);
}

TEST_CASE("LIS Option Length Limit", "[Utility.Solver]") {
    SolverSetting<double> setting;

    std::string command{"-i fgmres -p ilut "};
    command.append(2048, 'x');

    std::istringstream long_command{command};
    setting.set_lis_option(long_command);

    REQUIRE(setting.option.length() <= 1024);
    REQUIRE(setting.option.starts_with("-i fgmres"));
}
