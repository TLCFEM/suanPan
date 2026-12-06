/*******************************************************************************
 * Copyright (C) 2017-2026 Theodore Chang
 *
 * This program is free software: you can redistribute it and/or modify it under
 * the terms of the GNU General Public License as published by the Free Software
 * Foundation, either version 3 of the License, or (at your option) any later
 * version.
 *
 * This program is distributed in the hope that it will be useful, but WITHOUT
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with
 * this program.  If not, see <http://www.gnu.org/licenses/>.
 ******************************************************************************/
/**
 * @file TestMetaMatAll.cpp
 * @brief Exhaustive validation and benchmarks of every MetaMat available in
 *        the current build.
 *
 * The same symmetric positive definite band matrix is solved by every matrix
 * type.  Its bandwidth is one percent of the matrix size.  Double precision
 * matrices are solved with both the full precision and the mixed precision
 * (float factorisation with double refinement) algorithms.  Single precision
 * matrices are solved with their native float factorisation.
 *
 * Optional solvers are guarded by the macros used by CMake so the file also
 * compiles when MKL, CUDA, MAGMA or MPI are disabled.  A few solvers only
 * support double precision (LIS and the oneMKL FGMRES wrapper), those are
 * registered for double only.
 *
 * The benchmark defaults to a small matrix for CI.  Define the environment
 * variable SUANPAN_BENCHMARK_SIZE to run a larger problem, for example 4096 as
 * used in UnitTest/MetaMatBenchmark.md.
 *
 * @author tlc
 * @date 30/11/2026
 * @version 0.3.0
 * @addtogroup Utility
 * @{
 */

#include "CatchHeader.h"

#include <Domain/MetaMat/MetaMat>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

namespace {
    constexpr uword N_VALIDATION = 256;
    constexpr uword N_BENCHMARK = 512;

    // The committed default is intentionally small so the regular CI run stays
    // fast.  The report used a 4k matrix with a one percent bandwidth, which can
    // be reproduced with SUANPAN_BENCHMARK_SIZE=4096.
    uword benchmark_size() {
        const auto* env = std::getenv("SUANPAN_BENCHMARK_SIZE");
        if(nullptr == env) return N_BENCHMARK;

        const auto size = std::strtoul(env, nullptr, 10);
        return size < uword{8} ? N_BENCHMARK : static_cast<uword>(size);
    }

    template<sp_d T> SpMat<T> make_problem_matrix(const uword n, const uword band) {
        const auto width = 2 * band + 1;
        Mat<T> diagonals(n, width, fill::zeros);
        ivec offsets(static_cast<arma::uword>(width));

        T off_sum{};
        for(uword I = 0; I < width; ++I) {
            const auto offset = static_cast<int>(I) - static_cast<int>(band);
            offsets(I) = offset;
            if(0 == offset) continue;
            const auto value = T(1) / T(std::abs(offset) + 1);
            diagonals.col(I).fill(value);
            off_sum += value;
        }
        diagonals.col(band).fill(T(1) + off_sum);

        return spdiags(diagonals, offsets, n, n);
    }

    template<sp_d T> Col<T> make_problem_solution(const uword n) {
        Col<T> exact(n);
        for(uword I = 0; I < n; ++I) exact(I) = std::sin(T(.1) * T(I + 1));
        return exact;
    }

    // The right hand side is built from a known solution, so every solver can
    // be checked without depending on another solver.
    template<sp_d T> struct Problem {
        const uword n;
        const uword band;
        const SpMat<T> matrix;
        const Col<T> exact;
        const Col<T> rhs;

        explicit Problem(const uword in_n)
            : n(in_n)
            , band(std::max(n / uword{100}, uword{3}))
            , matrix(make_problem_matrix<T>(n, band))
            , exact(make_problem_solution<T>(n))
            , rhs(matrix * exact) {}
    };

    template<sp_d T> struct Entry {
        std::string name;
        std::function<shared_ptr<MetaMat<T>>(const Problem<T>&)> make;
        std::function<void(MetaMat<T>&)> setup{};
        T tolerance{};
    };

    template<sp_d T> void add(std::vector<Entry<T>>& entries, std::string name, std::function<shared_ptr<MetaMat<T>>(const Problem<T>&)> make, std::function<void(MetaMat<T>&)> setup = {}, const T tolerance = T(0)) {
        entries.push_back({std::move(name), std::move(make), std::move(setup), tolerance});
    }

    template<sp_d T> void fill(MetaMat<T>& A, const Problem<T>& P) {
        A.zeros();
        for(auto J = P.matrix.begin(); J != P.matrix.end(); ++J) A.at(J.row(), J.col()) = *J;
    }

    template<sp_d T> T default_tolerance(const uword n) { return T(100) * std::numeric_limits<T>::epsilon() * T(n); }

    template<sp_d T> void configure(MetaMat<T>& A, const Precision precision) {
        auto& setting = A.get_solver_setting();
        setting.precision = precision;
        setting.tolerance = std::numeric_limits<T>::epsilon() * T(100);
        setting.iterative_refinement = 5;
    }

    template<sp_d T> T validate_tolerance(const Entry<T>& entry, const Problem<T>& P) { return entry.tolerance > T(0) ? entry.tolerance : default_tolerance<T>(P.n); }

    template<sp_d T> void validate(const Entry<T>& entry, const Problem<T>& P, const Precision precision) {
        auto A = entry.make(P);
        if(entry.setup) entry.setup(*A);
        configure(*A, precision);

        const auto tolerance = validate_tolerance(entry, P);
        Col<T> X;

        // unfactored solve
        fill(*A, P);
        REQUIRE(SUANPAN_SUCCESS == A->solve(X, P.rhs));
        REQUIRE(arma::norm(X - P.exact, "inf") < tolerance);

        // the matrix must still be usable without rebuilding the factorisation
        REQUIRE(SUANPAN_SUCCESS == A->solve(X, P.rhs));
        REQUIRE(arma::norm(X - P.exact, "inf") < tolerance);

        // r-value right hand side after the matrix has been changed
        fill(*A, P);
        REQUIRE(SUANPAN_SUCCESS == A->solve(X, Mat<T>(P.rhs)));
        REQUIRE(arma::norm(X - P.exact, "inf") < tolerance);
    }

    template<sp_d T> void benchmark(const Entry<T>& entry, const Problem<T>& P, const Precision precision) {
        auto A = entry.make(P);
        if(entry.setup) entry.setup(*A);
        configure(*A, precision);

        const auto tolerance = validate_tolerance(entry, P);
        const auto title = entry.name + (std::is_same_v<T, double> ? " double " : " float ") + (Precision::FULL == precision ? "Full" : "Mixed") + " N=" + std::to_string(P.n);
        Col<T> X;

        BENCHMARK(title.c_str()) {
            fill(*A, P);
            REQUIRE(SUANPAN_SUCCESS == A->solve(X, P.rhs));
            REQUIRE(arma::norm(X - P.exact, "inf") < tolerance);
        };
    }

    template<sp_d T> std::vector<Entry<T>> make_entries(const Problem<T>& P) {
        std::vector<Entry<T>> entries;
        const auto band = P.band;

        add<T>(entries, "FullMat", [](const Problem<T>& p) { return std::make_shared<FullMat<T>>(p.n, p.n); });
        add<T>(entries, "SymmPackMat", [](const Problem<T>& p) { return std::make_shared<SymmPackMat<T>>(p.n); });
        add<T>(entries, "BandMat", [band](const Problem<T>& p) { return std::make_shared<BandMat<T>>(p.n, band, band); });
        add<T>(entries, "BandMatSpike", [band](const Problem<T>& p) { return std::make_shared<BandMatSpike<T>>(p.n, band, band); });
        add<T>(entries, "BandSymmMat", [band](const Problem<T>& p) { return std::make_shared<BandSymmMat<T>>(p.n, band); });
        add<T>(entries, "SparseMatSuperLU", [](const Problem<T>& p) { return std::make_shared<SparseMatSuperLU<T>>(p.n, p.n); });

#ifdef SUANPAN_MKL
        add<T>(entries, "SparseMatPARDISO", [](const Problem<T>& p) { return std::make_shared<SparseMatPARDISO<T>>(p.n, p.n); });
        add<T>(entries, "SparseSymmMatPARDISO", [](const Problem<T>& p) { return std::make_shared<SparseSymmMatPARDISO<T>>(p.n, p.n); });
#endif

#ifdef SUANPAN_CUDA
        add<T>(entries, "FullMatCUDA", [](const Problem<T>& p) { return std::make_shared<FullMatCUDA<T>>(p.n, p.n); });
        add<T>(entries, "BandMatSpikeGPU", [band](const Problem<T>& p) { return std::make_shared<BandMatSpikeGPU<T>>(p.n, band, band); });
        add<T>(entries, "SparseMatCUDA", [](const Problem<T>& p) { return std::make_shared<SparseMatCUDA<T>>(p.n, p.n); });

#ifdef SUANPAN_MAGMA
        add<T>(entries, "BandMatMAGMA", [band](const Problem<T>& p) { return std::make_shared<BandMatMAGMA<T>>(p.n, band, band); });
        add<T>(entries, "SparseMatMAGMA", [](const Problem<T>& p) { return std::make_shared<SparseMatMAGMA<T>>(p.n, p.n); });
#endif
#endif

#ifdef SUANPAN_DISTRIBUTED
        add<T>(entries, "FullMatCluster", [](const Problem<T>& p) { return std::make_shared<FullMatCluster<T>>(p.n, p.n); });
        add<T>(entries, "FullSymmMatCluster", [](const Problem<T>& p) { return std::make_shared<FullSymmMatCluster<T>>(p.n, p.n); });
        add<T>(entries, "BandMatCluster", [band](const Problem<T>& p) { return std::make_shared<BandMatCluster<T>>(p.n, band, band); });
        add<T>(entries, "BandSymmMatCluster", [band](const Problem<T>& p) { return std::make_shared<BandSymmMatCluster<T>>(p.n, band); });
        add<T>(entries, "SparseMatClusterMUMPS", [](const Problem<T>& p) { return std::make_shared<SparseMatClusterMUMPS<T>>(p.n, p.n); });
        add<T>(entries, "SparseSymmMatClusterMUMPS", [](const Problem<T>& p) { return std::make_shared<SparseSymmMatClusterMUMPS<T>>(p.n, p.n); });
        add<T>(entries, "SparseSPDMatClusterMUMPS", [](const Problem<T>& p) { return std::make_shared<SparseSPDMatClusterMUMPS<T>>(p.n, p.n); });
#ifdef SUANPAN_MKL
        add<T>(entries, "SparseMatClusterPARDISO", [](const Problem<T>& p) { return std::make_shared<SparseMatClusterPARDISO<T>>(p.n, p.n); });
        add<T>(entries, "SparseSymmMatClusterPARDISO", [](const Problem<T>& p) { return std::make_shared<SparseSymmMatClusterPARDISO<T>>(p.n, p.n); });
        add<T>(entries, "SparseSPDMatClusterPARDISO", [](const Problem<T>& p) { return std::make_shared<SparseSPDMatClusterPARDISO<T>>(p.n, p.n); });
#endif
#endif

        return entries;
    }

    // LIS and the oneMKL FGMRES wrapper only support double precision.
    void add_double_only(std::vector<Entry<double>>& entries) {
#ifdef SUANPAN_MKL
        add<double>(entries, "SparseMatFGMRES", [](const Problem<double>& p) { return std::make_shared<SparseMatFGMRES<double>>(p.n, p.n); });
#endif

#ifdef SUANPAN_DISTRIBUTED
        add<double>(entries, "SparseMatClusterLIS", [](const Problem<double>& p) { return std::make_shared<SparseMatClusterLIS<double>>(p.n, p.n); }, [](MetaMat<double>& A) {
            std::istringstream empty;
            A.get_solver_setting().set_lis_option(empty);
            A.get_solver_setting().option += " -tol 1e-10"; }, 1E-8);
#endif
    }
} // namespace

TEST_CASE("MetaMat Validation", "[MetaMat][MetaMat.Validation]") {
    const Problem<double> P_D(N_VALIDATION);
    auto entries_d = make_entries(P_D);
    add_double_only(entries_d);

    for(const auto& entry : entries_d) {
        validate(entry, P_D, Precision::FULL);
        validate(entry, P_D, Precision::MIXED);
    }

    const Problem<float> P_F(N_VALIDATION);
    for(const auto& entry : make_entries(P_F)) validate(entry, P_F, Precision::FULL);
}

TEST_CASE("MetaMat Benchmark", "[.benchmark][MetaMat][MetaMat.Benchmark]") {
    const auto N = benchmark_size();

    const Problem<double> P_D(N);
    auto entries_d = make_entries(P_D);
    add_double_only(entries_d);

    for(const auto& entry : entries_d) {
        benchmark(entry, P_D, Precision::FULL);
        benchmark(entry, P_D, Precision::MIXED);
    }

    const Problem<float> P_F(N);
    for(const auto& entry : make_entries(P_F)) benchmark(entry, P_F, Precision::FULL);
}

//! @}
