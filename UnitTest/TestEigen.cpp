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

#include <Domain/Factory.hpp>
#include <Domain/MetaMat/MetaMat>
#include <Toolbox/eigen_solver.h>

using namespace suanpan::eigen;

TEST_CASE("Generalized Eigen Solve", "[Utility][Utility.Eigen]") {
    constexpr auto N = 100;

    const vec D = regspace(1, 1, N);

    for(auto L = 0; L < N; ++L) {
        constexpr auto Q = 6;
        const mat P = orth(randn(D.n_elem, D.n_elem));

        mat K = P * diagmat(D) * P.t();

        mat M = 2. * eye(size(K));

        auto KK = std::make_shared<FullMat<double>>(D.n_elem, D.n_elem);

        for(uword I{0}; I < D.n_elem; ++I)
            for(uword J{0}; J < D.n_elem; ++J) KK->at(J, I) = K(J, I);

        auto MM = std::make_shared<FullMat<double>>(D.n_elem, D.n_elem);

        for(uword I{0}; I < D.n_elem; ++I) MM->at(I, I) = M(I, I);

        vec eigval;
        mat eigvec;

        REQUIRE(eig_solve(eigval, eigvec, KK, MM->unique_copy(), Q, "SM") == 0);

        for(auto I = 0; I < Q; ++I)
            REQUIRE(Approx(eigval(I)) == .5 * I + .5);

        REQUIRE(eig_solve(eigval, eigvec, KK, MM->unique_copy(), Q, "LM") == 0);

        for(auto I = 0; I < Q; ++I)
            REQUIRE(Approx(eigval(Q - 1 - I)) == .5 * (N - I));

        cx_vec cx_eigval;
        cx_mat cx_eigvec;

        REQUIRE(eig_solve(cx_eigval, cx_eigvec, KK->unique_copy(), MM->unique_copy(), Q, "LM") == 0);

        for(auto I = 0; I < Q; ++I)
            REQUIRE(Approx(cx_eigval(I).real()) == .5 * I + .5);
    }
}

namespace {
    template<typename MT> void assign(MT& in_mat, const mat& in_ref) {
        for(uword I{0}; I < in_ref.n_rows; ++I)
            for(uword J{0}; J < in_ref.n_cols; ++J) in_mat.at(I, J) = in_ref(I, J);
    }

    mat tridiagonal(const uword N) {
        mat K(N, N, fill::zeros);

        for(uword I{0}; I < N; ++I) {
            K(I, I) = 2.;
            if(I > 0) K(I, I - 1) = -1.;
            if(I < N - 1) K(I, I + 1) = -1.;
        }

        return K;
    }

    void require_eigen(const vec& eigval, const vec& ref, const double tol = 1E-8) {
        REQUIRE(eigval.n_elem == ref.n_elem);

        const vec sorted = sort(eigval);

        for(uword I{0}; I < ref.n_elem; ++I) REQUIRE(sorted(I) == Approx(ref(I)).epsilon(tol));
    }

    vec tridiagonal_eigen(const uword N) {
        vec eigval;
        mat eigvec;

        eig_sym(eigval, eigvec, tridiagonal(N));

        return sort(eigval);
    }

    shared_ptr<Factory<double>> make_factory(const shared_ptr<MetaMat<double>>& K, const shared_ptr<MetaMat<double>>& M, const StorageScheme scheme, const unsigned low_band = 0, const unsigned up_band = 0) {
        auto factory = std::make_shared<Factory<double>>(static_cast<unsigned>(K->n_rows), AnalysisType::EIGEN, scheme);
        factory->set_stiffness(K);
        factory->set_mass(M);
        factory->set_bandwidth(low_band, up_band);
        return factory;
    }
} // namespace

#ifndef SUANPAN_DISTRIBUTED
TEST_CASE("FEAST Dense Solver", "[Utility][Utility.Eigen]") {
    constexpr auto N = 8;

    mat K(N, N, fill::zeros), M(N, N, fill::zeros);

    for(uword I{0}; I < N; ++I) {
        K(I, I) = static_cast<double>(I + 1);
        M(I, I) = 1.;
    }

    auto KK = std::make_shared<FullMat<double>>(N, N);
    auto MM = std::make_shared<FullMat<double>>(N, N);

    assign(*KK, K);
    assign(*MM, M);

    const auto factory = make_factory(KK, MM, StorageScheme::FULL);

    REQUIRE(feast_solve(factory, N, .5 * (N + 1), 1. * N) == SUANPAN_SUCCESS);
    REQUIRE(factory->get_eigenvector().n_cols == factory->get_eigenvalue().n_elem);

    require_eigen(factory->get_eigenvalue(), regspace(1., 1., static_cast<double>(N)));
}

TEST_CASE("FEAST Band Solver", "[Utility][Utility.Eigen]") {
    constexpr auto N = 10;

    const mat K = tridiagonal(N);
    const mat M = eye<mat>(N, N);

    auto KK = std::make_shared<BandMat<double>>(N, 1, 1);
    auto MM = std::make_shared<BandMat<double>>(N, 1, 1);

    assign(*KK, K);
    assign(*MM, M);

    const auto factory = make_factory(KK, MM, StorageScheme::BAND, 1, 1);

    REQUIRE(feast_solve(factory, N, 2., 1.95) == SUANPAN_SUCCESS);
    REQUIRE(factory->get_eigenvector().n_cols == factory->get_eigenvalue().n_elem);

    require_eigen(factory->get_eigenvalue(), tridiagonal_eigen(N));
}

TEST_CASE("FEAST SPIKE Solver", "[Utility][Utility.Eigen]") {
    constexpr auto N = 10;

    const mat K = tridiagonal(N);
    const mat M = eye<mat>(N, N);

    auto KK = std::make_shared<BandMatSpike<double>>(N, 1, 1);
    auto MM = std::make_shared<BandMatSpike<double>>(N, 1, 1);

    assign(*KK, K);
    assign(*MM, M);

    const auto factory = make_factory(KK, MM, StorageScheme::BAND, 1, 1);
    factory->set_solver_type(SolverType::SPIKE);

    REQUIRE(feast_solve(factory, N, 2., 1.95) == SUANPAN_SUCCESS);
    REQUIRE(factory->get_eigenvector().n_cols == factory->get_eigenvalue().n_elem);

    require_eigen(factory->get_eigenvalue(), tridiagonal_eigen(N));
}

TEST_CASE("FEAST Band Symmetric Solver", "[Utility][Utility.Eigen]") {
    constexpr auto N = 10;

    const mat K = tridiagonal(N);
    const mat M = eye<mat>(N, N);

    auto KK = std::make_shared<BandSymmMat<double>>(N, 1);
    auto MM = std::make_shared<BandSymmMat<double>>(N, 1);

    assign(*KK, K);
    assign(*MM, M);

    const auto factory = make_factory(KK, MM, StorageScheme::BANDSYMM, 1, 1);

    REQUIRE(feast_solve(factory, N, 2., 1.95) == SUANPAN_SUCCESS);
    REQUIRE(factory->get_eigenvector().n_cols == factory->get_eigenvalue().n_elem);

    require_eigen(factory->get_eigenvalue(), tridiagonal_eigen(N));
}
#endif

TEST_CASE("FEAST Sparse Solver", "[Utility][Utility.Eigen]") {
    constexpr auto N = 10;

    const mat K = tridiagonal(N);
    const mat M = eye<mat>(N, N);

    auto KK = std::make_shared<SparseMatSuperLU<double>>(N, N);
    auto MM = std::make_shared<SparseMatSuperLU<double>>(N, N);

    assign(*KK, K);
    assign(*MM, M);

    const auto factory = make_factory(KK, MM, StorageScheme::SPARSE);

    REQUIRE(feast_solve(factory, N, 2., 1.95) == SUANPAN_SUCCESS);
    REQUIRE(factory->get_eigenvector().n_cols == factory->get_eigenvalue().n_elem);

    require_eigen(factory->get_eigenvalue(), tridiagonal_eigen(N));
}
