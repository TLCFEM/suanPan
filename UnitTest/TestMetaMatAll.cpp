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
 * @file TestMetaMatAll.cpp
 * @brief Exhaustive validation and benchmarks of every MetaMat available in
 *        the current build.
 *
 * For each matrix type three algorithms are exercised: double precision with
 * full (FULL) precision arithmetic, double precision with the mixed precision
 * iterative refinement algorithm (MIXED), and single precision (float).  GPU
 * solvers use single precision factorisation with double precision refinement
 * when MIXED is requested; host data is always kept in its native type.
 *
 * @author tlc
 * @date 30/11/2026
 * @version 0.1.0
 * @addtogroup Utility
 * @{
 */

#include "CatchHeader.h"

#include <Domain/MetaMat/MetaMat>
#include <functional>

namespace {
    template<typename MT, typename ET> void run_case(const std::string& title, const std::function<MT(uword)>& maker, const Precision P, const uword N) {
        const auto C = randu<Col<ET>>(N);

        auto V = Mat<ET>(N, 5, fill::ones);
        V.col(2) += ET(10) * C + ET(10);
        const auto B = spdiags(V, ivec{-2, -1, 0, 1, 2}, N, N);
        const auto X_EXPECTED = spsolve(B, C, "superlu");

        auto A = maker(N);
        A.get_solver_setting().precision = P;
        A.get_solver_setting().tolerance = std::numeric_limits<ET>::epsilon() * 100;
        A.get_solver_setting().iterative_refinement = 5;

        const auto fill = [&] {
            A.zeros();
            for(auto J = B.begin(); J != B.end(); ++J) A.at(J.row(), J.col()) = *J;
        };

        const auto tolerance = static_cast<ET>(std::numeric_limits<ET>::epsilon() * 1000 * N);
        Col<ET> X;

        // validation: full solve, factored solve and r-value solve
        fill();
        REQUIRE(SUANPAN_SUCCESS == A.solve(X, C));
        REQUIRE(norm(X_EXPECTED - X) < tolerance);
        REQUIRE(SUANPAN_SUCCESS == A.solve(X, C));
        REQUIRE(norm(X_EXPECTED - X) < tolerance);
        fill();
        REQUIRE(SUANPAN_SUCCESS == A.solve(X, Mat<ET>(C)));
        REQUIRE(norm(X_EXPECTED - X) < tolerance);

        // benchmark: each sample assembles the matrix and factorises it again
        BENCHMARK((title + " N=" + std::to_string(N)).c_str()) {
            fill();
            REQUIRE(SUANPAN_SUCCESS == A.solve(X, C));
            REQUIRE(norm(X_EXPECTED - X) < tolerance);
        };
    }

    template<typename MTD, typename MTF> void run_type(const std::string& name, const std::function<MTD(uword)>& make_double, const std::function<MTF(uword)>& make_float, const uword N) {
        run_case<MTD, double>(name + " double Full", make_double, Precision::FULL, N);
        run_case<MTD, double>(name + " double Mixed", make_double, Precision::MIXED, N);
        run_case<MTF, float>(name + " float", make_float, Precision::FULL, N);
    }

    template<typename MTD, typename MTF> void run_type_all_sizes(const std::string& name, const std::function<MTD(uword)>& make_double, const std::function<MTF(uword)>& make_float) {
        for(const uword N : {uword{2048}, uword{4096}}) run_type(name, make_double, make_float, N);
    }
} // namespace

TEST_CASE("MetaMat Validation", "[MetaMat.Validation]") {
    const auto band = [](const uword N) { return std::max(N / uword{200}, uword{3}); };

    run_type_all_sizes<FullMat<double>, FullMat<float>>("Full", [](const uword N) { return FullMat<double>(N, N); }, [](const uword N) { return FullMat<float>(N, N); });
    run_type_all_sizes<SymmPackMat<double>, SymmPackMat<float>>("SymmPack", [](const uword N) { return SymmPackMat<double>(N); }, [](const uword N) { return SymmPackMat<float>(N); });
    run_type_all_sizes<BandMat<double>, BandMat<float>>("Band", [&](const uword N) { return BandMat<double>(N, band(N), band(N)); }, [&](const uword N) { return BandMat<float>(N, band(N), band(N)); });
    run_type_all_sizes<BandMatSpike<double>, BandMatSpike<float>>("BandSpike", [&](const uword N) { return BandMatSpike<double>(N, band(N), band(N)); }, [&](const uword N) { return BandMatSpike<float>(N, band(N), band(N)); });
    run_type_all_sizes<BandSymmMat<double>, BandSymmMat<float>>("BandSymm", [&](const uword N) { return BandSymmMat<double>(N, band(N)); }, [&](const uword N) { return BandSymmMat<float>(N, band(N)); });
    run_type_all_sizes<SparseMatSuperLU<double>, SparseMatSuperLU<float>>("SparseSuperLU", [](const uword N) { return SparseMatSuperLU<double>(N, N); }, [](const uword N) { return SparseMatSuperLU<float>(N, N); });

#ifdef SUANPAN_CUDA
    run_type_all_sizes<FullMatCUDA<double>, FullMatCUDA<float>>("GPUFull", [](const uword N) { return FullMatCUDA<double>(N, N); }, [](const uword N) { return FullMatCUDA<float>(N, N); });
    run_type_all_sizes<BandMatSpikeGPU<double>, BandMatSpikeGPU<float>>("GPUBandSpike", [&](const uword N) { return BandMatSpikeGPU<double>(N, band(N), band(N)); }, [&](const uword N) { return BandMatSpikeGPU<float>(N, band(N), band(N)); });
    run_type_all_sizes<SparseMatCUDA<double>, SparseMatCUDA<float>>("GPUSparse", [](const uword N) { return SparseMatCUDA<double>(N, N); }, [](const uword N) { return SparseMatCUDA<float>(N, N); });
#endif

#ifdef SUANPAN_MAGMA
    run_type_all_sizes<BandMatMAGMA<double>, BandMatMAGMA<float>>("MAGMABand", [&](const uword N) { return BandMatMAGMA<double>(N, band(N), band(N)); }, [&](const uword N) { return BandMatMAGMA<float>(N, band(N), band(N)); });
    run_type_all_sizes<SparseMatMAGMA<double>, SparseMatMAGMA<float>>("MAGMASparse", [](const uword N) { return SparseMatMAGMA<double>(N, N); }, [](const uword N) { return SparseMatMAGMA<float>(N, N); });
#endif
}

//! @}
