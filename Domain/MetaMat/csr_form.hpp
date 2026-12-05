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
 * @class csr_form
 * @brief Compressed sparse row storage.
 *
 * @author tlc
 * @date 15/05/2022
 * @version 0.1.0
 * @file csr_form.hpp
 * @addtogroup MetaMat
 * @{
 */

#ifndef CSR_FORM_HPP
#define CSR_FORM_HPP

#include "triplet_form.hpp"

template<sp_d data_t, sp_i index_t> class csc_form;

template<sp_d data_t, sp_i index_t> class csr_form final {
    using index_ptr = std::unique_ptr<index_t[]>;
    using data_ptr = std::unique_ptr<data_t[]>;

    index_ptr row_ptr = nullptr; // index storage
    index_ptr col_idx = nullptr; // index storage
    data_ptr val_idx = nullptr;  // value storage

    template<sp_d in_dt, sp_i in_it> void copy_to(in_it* const new_row_ptr, in_it* const new_col_idx, in_dt* const new_val_idx) const {
        suanpan::for_each(n_rows + 1, [&](const index_t I) { new_row_ptr[I] = in_it(row_ptr[I]); });
        suanpan::for_each(n_elem, [&](const index_t I) {
            new_col_idx[I] = in_it(col_idx[I]);
            new_val_idx[I] = in_dt(val_idx[I]);
        });
    }

    void init(const index_t in_elem) {
        row_ptr = std::move(index_ptr(new index_t[n_rows + 1]));
        col_idx = std::move(index_ptr(new index_t[in_elem]));
        val_idx = std::move(data_ptr(new data_t[in_elem]));
    }

public:
    const index_t n_rows = 0;
    const index_t n_cols = 0;
    const index_t n_elem = 0;

    csr_form() = default;
    csr_form(const csr_form&);
    csr_form(csr_form&&) noexcept;
    csr_form& operator=(const csr_form&);
    csr_form& operator=(csr_form&&) noexcept;
    ~csr_form() = default;

    [[nodiscard]] const index_t* row_mem() const { return row_ptr.get(); }

    [[nodiscard]] const index_t* col_mem() const { return col_idx.get(); }

    [[nodiscard]] const data_t* val_mem() const { return val_idx.get(); }

    [[nodiscard]] index_t* row_mem() { return row_ptr.get(); }

    [[nodiscard]] index_t* col_mem() { return col_idx.get(); }

    [[nodiscard]] data_t* val_mem() { return val_idx.get(); }

    [[nodiscard]] data_t max() const {
        if(0 == n_elem) return data_t(0);
        return *suanpan::max_element(val_idx.get(), val_idx.get() + n_elem);
    }

    void print() const;

    template<sp_d T2> csr_form operator*(const T2 scalar) const {
        auto copy = *this;
        return copy *= scalar;
    }

    template<sp_d T2> csr_form operator/(const T2 scalar) const {
        auto copy = *this;
        return copy /= scalar;
    }

    template<sp_d T2> csr_form& operator*=(const T2 scalar) {
        suanpan_for_each(val_idx.get(), val_idx.get() + n_elem, [=](data_t& I) { I *= data_t(scalar); });
        return *this;
    }

    template<sp_d T2> csr_form& operator/=(const T2 scalar) {
        suanpan_for_each(val_idx.get(), val_idx.get() + n_elem, [=](data_t& I) { I /= data_t(scalar); });
        return *this;
    }

    template<sp_d in_dt, sp_i in_it> explicit csr_form(triplet_form<in_dt, in_it>&, SparseBase = SparseBase::ZERO, bool = false);

    template<sp_d in_dt, sp_i in_it> explicit csr_form(triplet_form<in_dt, in_it>&& in_mat, const SparseBase in_base = SparseBase::ZERO, const bool in_full = false)
        : csr_form(in_mat, in_base, in_full) {}

    template<sp_d in_dt, sp_i in_it> csr_form& operator=(triplet_form<in_dt, in_it>&);

    data_t operator()(const index_t in_row, const index_t in_col) const {
        if(in_row < n_rows && in_col < n_cols)
            for(auto I = row_ptr[in_row]; I < row_ptr[in_row + 1]; ++I)
                if(in_col == col_idx[I]) return val_idx[I];
        return data_t(0);
    }

    Mat<data_t> operator*(const Col<data_t>& in_mat) const {
        Mat<data_t> out_mat = arma::zeros<Mat<data_t>>(in_mat.n_rows, 1);

        suanpan::for_each(n_rows, [&](const index_t I) { for(auto J = row_ptr[I]; J < row_ptr[I + 1]; ++J) out_mat(I) += val_idx[J] * in_mat(col_idx[J]); });

        return out_mat;
    }

    Mat<data_t> operator*(const Mat<data_t>& in_mat) const {
        Mat<data_t> out_mat = arma::zeros<Mat<data_t>>(in_mat.n_rows, in_mat.n_cols);

        if(1 == in_mat.n_cols) {
            const auto* const src = in_mat.memptr();
            auto* const dst = out_mat.memptr();
            suanpan::for_each(n_rows, [&](const index_t I) {
                auto sum = data_t(0);
                for(auto J = row_ptr[I]; J < row_ptr[I + 1]; ++J) sum += val_idx[J] * src[col_idx[J]];
                dst[I] = sum;
            });
        }
        else
            suanpan::for_each(n_rows, [&](const index_t I) {
                for(auto J = row_ptr[I]; J < row_ptr[I + 1]; ++J) {
                    const auto col = static_cast<uword>(col_idx[J]);
                    const auto val = val_idx[J];
                    for(uword K{0}; K < in_mat.n_cols; ++K) out_mat(static_cast<uword>(I), K) += val * in_mat(col, K);
                }
            });

        return out_mat;
    }
};

template<sp_d data_t, sp_i index_t> csr_form<data_t, index_t>::csr_form(const csr_form& in_mat)
    : n_rows{in_mat.n_rows}
    , n_cols{in_mat.n_cols}
    , n_elem{in_mat.n_elem} {
    init(n_elem);
    in_mat.copy_to(row_ptr.get(), col_idx.get(), val_idx.get());
}

template<sp_d data_t, sp_i index_t> csr_form<data_t, index_t>::csr_form(csr_form&& in_mat) noexcept
    : row_ptr{std::move(in_mat.row_ptr)}
    , col_idx{std::move(in_mat.col_idx)}
    , val_idx{std::move(in_mat.val_idx)}
    , n_rows{in_mat.n_rows}
    , n_cols{in_mat.n_cols}
    , n_elem{in_mat.n_elem} {}

template<sp_d data_t, sp_i index_t> csr_form<data_t, index_t>& csr_form<data_t, index_t>::operator=(const csr_form& in_mat) {
    if(this == &in_mat) return *this;
    access::rw(n_rows) = in_mat.n_rows;
    access::rw(n_cols) = in_mat.n_cols;
    access::rw(n_elem) = in_mat.n_elem;
    init(n_elem);
    in_mat.copy_to(row_ptr.get(), col_idx.get(), val_idx.get());
    return *this;
}

template<sp_d data_t, sp_i index_t> csr_form<data_t, index_t>& csr_form<data_t, index_t>::operator=(csr_form&& in_mat) noexcept {
    if(this == &in_mat) return *this;
    access::rw(n_rows) = in_mat.n_rows;
    access::rw(n_cols) = in_mat.n_cols;
    access::rw(n_elem) = in_mat.n_elem;
    row_ptr = std::move(in_mat.row_ptr);
    col_idx = std::move(in_mat.col_idx);
    val_idx = std::move(in_mat.val_idx);
    return *this;
}

template<sp_d data_t, sp_i index_t> void csr_form<data_t, index_t>::print() const {
    suanpan_info("A sparse matrix in triplet form with size of {} by {}, the sparsity of {:.3f}%.\n", n_rows, n_cols, 1E2 - static_cast<double>(n_elem) / static_cast<double>(n_rows) / static_cast<double>(n_cols) * 1E2);
    if(n_elem > index_t(1000)) {
        suanpan_info("More than 1000 elements exist.\n");
        return;
    }

    index_t c_idx = 1;
    for(index_t I = 0; I < n_elem; ++I) {
        while(I >= row_ptr[c_idx]) ++c_idx;
        suanpan_info("({}, {}) ===> {:+.8E}\n", c_idx - 1, col_idx[I], val_idx[I]);
    }
}

/**
 * @brief Constructs a CSR (Compressed Sparse Row) representation of a sparse matrix from a triplet-form matrix.
 *
 * @tparam data_t The data type of the values in the sparse matrix.
 * @tparam index_t The data type of the indices in the sparse matrix.
 * @tparam in_dt The data type of the input triplet-form matrix values.
 * @tparam in_it The data type of the input triplet-form matrix indices.
 * @param in_mat The input matrix in triplet form.
 * @param base The base for indexing (e.g., 0 for zero-based indexing, 1 for one-based indexing).
 * @param full A boolean flag indicating whether to include all diagonal entries.
 *
 * @details This constructor initializes the CSR representation of a sparse matrix by converting
 * the input triplet-form matrix. Depending on the `full` parameter, it either fully condenses
 * the triplet-form matrix or performs a partial condensation. The row pointers, column indices,
 * and values are computed and stored in the CSR format. The indexing is adjusted based on the
 * specified base (0 or 1).
 *
 * Some sparse solvers require the presence of all diagonal entries in the matrix, even if some are zeros.
 * The flag `full` indicates whether to include all diagonal entries in the CSR representation.
 * This is useful to stamp out some weird segfaults.
 *
 */
template<sp_d data_t, sp_i index_t> template<sp_d in_dt, sp_i in_it> csr_form<data_t, index_t>::csr_form(triplet_form<in_dt, in_it>& in_mat, const SparseBase base, const bool full)
    : n_rows(index_t(in_mat.n_rows))
    , n_cols(index_t(in_mat.n_cols)) {
    if(full) in_mat.full_csr_condense();
    else in_mat.csr_condense();

    init(access::rw(n_elem) = index_t(in_mat.n_elem));

    const sp_i auto shift = index_t(base);

    suanpan::for_each(in_mat.n_elem, [&](const in_it I) {
        col_idx[I] = index_t(in_mat.col_idx[I]) + shift;
        val_idx[I] = data_t(in_mat.val_idx[I]);
    });

    row_ptr[0] = shift;
    index_t current_row{0};
    for(index_t I{0}; I < index_t(in_mat.n_elem); ++I)
        while(current_row < index_t(in_mat.row_idx[I])) row_ptr[++current_row] = I + shift;
    while(current_row < n_rows) row_ptr[++current_row] = n_elem + shift;
}

template<sp_d data_t, sp_i index_t> template<sp_d in_dt, sp_i in_it> csr_form<data_t, index_t>& csr_form<data_t, index_t>::operator=(triplet_form<in_dt, in_it>& in_mat) {
    *this = csr_form(in_mat, SparseBase::ZERO, false);
    return *this;
}

#endif

//! @}
