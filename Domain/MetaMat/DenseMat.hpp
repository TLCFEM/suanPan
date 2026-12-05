/*******************************************************************************
 * Copyright (C) 2017-2026 Theodore Chang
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
/**
 * @class DenseMat
 * @brief A DenseMat class that holds matrices.
 *
 * @author tlc
 * @date 19/04/2021
 * @version 0.1.0
 * @file DenseMat.hpp
 * @addtogroup MetaMat
 * @{
 */

#ifndef DENSEMAT_HPP
#define DENSEMAT_HPP

#include "MetaMat.hpp"

template<sp_d T> uword round_up(const uword in_size) {
    constexpr auto multiple = 64llu / sizeof(T);
    return (in_size + multiple - 1u) / multiple * multiple;
}

template<sp_d T> class DenseMat : public MetaMat<T> {
protected:
    using MetaMat<T>::direct_solve;

    int direct_solve(Mat<T>& X, const Mat<T>& B) override { return this->direct_solve(X, Mat<T>(B)); }

    podarray<blas_int> pivot;
    podarray<float> s_memory; // float storage used in mixed precision algorithm

    std::unique_ptr<T[]> memory = nullptr;

    podarray<float> to_float() {
        podarray<float> f_memory(static_cast<uword>(this->n_elem));
        suanpan::for_each(this->n_elem, [&](const auto I) { f_memory(static_cast<uword>(I)) = static_cast<float>(memory[I]); });
        return f_memory;
    }

public:
    DenseMat(const uword in_rows, const uword in_cols, const std::uint64_t in_elem)
        : MetaMat<T>(in_rows, in_cols, in_elem)
        , memory(new T[this->n_elem]) {
        if(in_elem > std::numeric_limits<la_it>::max()) throw std::runtime_error("matrix size exceeds limit, please enable 64-bit indexing");
        DenseMat::zeros();
    }

    DenseMat(const DenseMat& old_mat)
        : MetaMat<T>(old_mat)
        , pivot(old_mat.pivot)
        , s_memory(old_mat.s_memory)
        , memory(new T[this->n_elem]) {
        suanpan::for_each(this->n_elem, [&](const auto I) { memory[I] = old_mat.memory[I]; });
    }

    DenseMat(DenseMat&&) = delete;
    DenseMat& operator=(const DenseMat&) = delete;
    DenseMat& operator=(DenseMat&&) = delete;
    ~DenseMat() override = default;

    [[nodiscard]] bool is_empty() const override { return 0 == this->n_elem; }

    void zeros() override {
        this->factored = false;
        arrayops::fill_zeros(memptr(), static_cast<uword>(this->n_elem));
    }

    [[nodiscard]] T max() const override {
        T max_value = T(1);
        for(uword I{0}; I < std::min(this->n_rows, this->n_cols); ++I)
            if(const auto t_val = this->operator()(I, I); t_val > max_value) max_value = t_val;
        return max_value;
    }

    [[nodiscard]] const T* memptr() const override { return memory.get(); }

    T* memptr() override { return memory.get(); }

    void scale_accu(const T scalar, const shared_ptr<MetaMat<T>>& M) override {
        if(nullptr == M) return;
        if(!M->triplet_mat.is_empty()) return this->scale_accu(scalar, M->triplet_mat);
        if(this->n_rows != M->n_rows || this->n_cols != M->n_cols || this->n_elem != M->n_elem) throw std::invalid_argument("size mismatch");
        const auto* const src = M->memptr();
        if(nullptr == src) return;
        auto* const dst = memptr();
        this->factored = false;
        if(1. == scalar) arrayops::inplace_plus(dst, src, static_cast<uword>(this->n_elem));
        else if(-1. == scalar) arrayops::inplace_minus(dst, src, static_cast<uword>(this->n_elem));
        else suanpan::for_each(this->n_elem, [&](const auto I) { dst[I] += scalar * src[I]; });
    }

    void scale_accu(const T scalar, const triplet_form<T, std::uint64_t>& M) override {
        if(this->n_rows != M.n_rows || this->n_cols != M.n_cols) throw std::invalid_argument("size mismatch");
        this->factored = false;
        const auto row = M.row_mem();
        const auto col = M.col_mem();
        const auto val = M.val_mem();
        if(1. == scalar)
            for(std::uint64_t I = 0; I < M.n_elem; ++I) this->at(static_cast<uword>(row[I]), static_cast<uword>(col[I])) += val[I];
        else if(-1. == scalar)
            for(std::uint64_t I = 0; I < M.n_elem; ++I) this->at(static_cast<uword>(row[I]), static_cast<uword>(col[I])) -= val[I];
        else
            for(std::uint64_t I = 0; I < M.n_elem; ++I) this->at(static_cast<uword>(row[I]), static_cast<uword>(col[I])) += scalar * val[I];
    }

    void operator*=(const T value) override {
        this->factored = false;
        arrayops::inplace_mul(memptr(), value, static_cast<uword>(this->n_elem));
    }

    void allreduce() override {
#ifdef SUANPAN_DISTRIBUTED
        comm_world.allreduce(mpl::plus<T>(), memory.get(), mpl::contiguous_layout<T>{this->n_elem});
#endif
    }
};

#endif

//! @}
