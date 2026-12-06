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
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 ******************************************************************************/
/**
 * @file TestGPUBenchmark.cpp
 * @brief Benchmarks the GPU based solvers using double precision host data.
 *
 * All matrices and vectors are assembled in double precision on the CPU.  The
 * GPU solvers are timed with both full double precision and the mixed
 * precision algorithm (float factorisation on the device with iterative
 * refinement in double precision on the host).  A CPU double precision solve
 * of the same system is included as a reference point.
 *
 * @author tlc
 * @date 30/11/2026
 * @version 0.1.0
 * @addtogroup Utility
 * @{
 */

#include "CatchHeader.h"

#include <Domain/MetaMat/MetaMat>

#ifdef SUANPAN_CUDA

namespace {
    constexpr auto N_TOLERANCE = 1E-10;

    template<typename MT> void fill_from(MT& A, const SpMat<double>& B) {
        A.zeros();
        for(auto J = B.begin(); J != B.end(); ++J) A.at(J.row(), J.col()) = *J;
    }

    template<typename MT> void benchmark_solver(const std::string& title, MT& A, const SpMat<double>& B, const Col<double>& C, const Col<double>& X_EXPECTED, const Precision P) {
        A.get_solver_setting().precision = P;
        A.get_solver_setting().tolerance = 1E-12;
        A.get_solver_setting().iterative_refinement = 5;

        Col<double> X;
        const auto tolerance = static_cast<double>(C.n_elem) * N_TOLERANCE;

        BENCHMARK(title.c_str()) {
            fill_from(A, B);
            REQUIRE(SUANPAN_SUCCESS == A.solve(X, C));
            REQUIRE(norm(X_EXPECTED - X) < tolerance);
        };
    }

    SpMat<double> create_matrix(const uword N) {
        const auto V = randu<Col<double>>(N);
        auto diagonals = Mat<double>(N, 5, fill::ones);
        diagonals.col(2) += 10 * V + 10;
        return spdiags(diagonals, ivec{-2, -1, 0, 1, 2}, N, N);
    }

    struct Problem {
        SpMat<double> B;
        Col<double> C;
        Col<double> X_EXPECTED;

        explicit Problem(const uword N)
            : B(create_matrix(N))
            , C(randu<Col<double>>(N))
            , X_EXPECTED(spsolve(B, C, "superlu")) {}
    };

    template<typename MT, typename ST> void benchmark_banded(const uword N) {
        const Problem problem(N);
        const auto band = std::max(N / uword{200}, uword{3});

        auto cpu = MT(N, band, band);
        benchmark_solver("CPU BandSpike double N=" + std::to_string(N), cpu, problem.B, problem.C, problem.X_EXPECTED, Precision::FULL);

        auto gpu = ST(N, band, band);
        benchmark_solver("GPU BandSpike double N=" + std::to_string(N), gpu, problem.B, problem.C, problem.X_EXPECTED, Precision::MIXED);
    }

    template<typename MT, typename ST> void benchmark_sparse(const uword N) {
        const Problem problem(N);

        auto cpu = MT(N, N);
        benchmark_solver("CPU SuperLU double N=" + std::to_string(N), cpu, problem.B, problem.C, problem.X_EXPECTED, Precision::FULL);

        auto gpu_full = ST(N, N);
        benchmark_solver("GPU Sparse full double N=" + std::to_string(N), gpu_full, problem.B, problem.C, problem.X_EXPECTED, Precision::FULL);

        auto gpu_mixed = ST(N, N);
        benchmark_solver("GPU Sparse mixed N=" + std::to_string(N), gpu_mixed, problem.B, problem.C, problem.X_EXPECTED, Precision::MIXED);
    }

    template<typename MT, typename ST> void benchmark_dense(const uword N) {
        const Problem problem(N);

        auto cpu = MT(N, N);
        benchmark_solver("CPU Full double N=" + std::to_string(N), cpu, problem.B, problem.C, problem.X_EXPECTED, Precision::FULL);

        auto gpu_full = ST(N, N);
        benchmark_solver("GPU Full full double N=" + std::to_string(N), gpu_full, problem.B, problem.C, problem.X_EXPECTED, Precision::FULL);

        auto gpu_mixed = ST(N, N);
        benchmark_solver("GPU Full mixed N=" + std::to_string(N), gpu_mixed, problem.B, problem.C, problem.X_EXPECTED, Precision::MIXED);
    }
} // namespace

TEST_CASE("GPU Banded Benchmark", "[.benchmark][GPU][GPU.Benchmark]") {
    for(const uword N : {uword{512}, uword{1024}, uword{2048}, uword{4096}}) benchmark_banded<BandMatSpike<double>, BandMatSpikeGPU<double>>(N);
}

TEST_CASE("GPU Sparse Benchmark", "[.benchmark][GPU][GPU.Benchmark]") {
    for(const uword N : {uword{512}, uword{1024}, uword{2048}}) benchmark_sparse<SparseMatSuperLU<double>, SparseMatCUDA<double>>(N);
}

TEST_CASE("GPU Dense Benchmark", "[.benchmark][GPU][GPU.Benchmark]") {
    for(const uword N : {uword{256}, uword{512}, uword{1024}}) benchmark_dense<FullMat<double>, FullMatCUDA<double>>(N);
}

// A small deterministic workload without BENCHMARK blocks, used for kernel
// level profiling with ncu.
TEST_CASE("GPU Profile", "[.benchmark][GPU][GPU.Profile]") {
    const Problem problem(1024);
    const auto band = std::max(problem.B.n_rows / uword{200}, uword{3});

    auto sparse = SparseMatCUDA<double>(problem.B.n_rows, problem.B.n_cols);
    fill_from(sparse, problem.B);
    sparse.get_solver_setting().precision = Precision::MIXED;
    Col<double> X;
    REQUIRE(SUANPAN_SUCCESS == sparse.solve(X, problem.C));

    auto full = FullMatCUDA<double>(problem.B.n_rows, problem.B.n_cols);
    fill_from(full, problem.B);
    full.get_solver_setting().precision = Precision::MIXED;
    REQUIRE(SUANPAN_SUCCESS == full.solve(X, problem.C));

    auto banded = BandMatSpikeGPU<double>(problem.B.n_rows, band, band);
    fill_from(banded, problem.B);
    REQUIRE(SUANPAN_SUCCESS == banded.solve(X, problem.C));
}

#endif

//! @}
