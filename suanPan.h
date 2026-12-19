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
/**
 * @file suanPan.h
 * @brief Global configuration, platform detection and version macros.
 *
 * @author tlc
 * @date 15/05/2022
 * @version 0.1.0
 * @addtogroup Utility
 * @{
 */

#pragma once

// SUANPAN_DEBUG
// _DEBUG --> MSVC
// DEBUG --> GCC
#if defined(_DEBUG) || defined(DEBUG) || !defined(NDEBUG)
#define SUANPAN_DEBUG
#define SUANPAN_EXTRA_DEBUG
#else
#define ARMA_NO_DEBUG
#endif

#ifdef SUANPAN_MKL
#define MKL_DIRECT_CALL
#endif

#ifdef SUANPAN_MAGMA
#ifndef SUANPAN_CUDA
#undef SUANPAN_MAGMA
#endif
#endif

// SUANPAN_WIN
// WIN32 _WIN32 __WIN32 __WIN32__ --> MSVC GCC
#if defined(WIN32) || defined(_WIN32) || defined(__WIN32) || defined(__WIN32__)
#ifndef SUANPAN_WIN
#define SUANPAN_WIN
#endif
#endif

// SUANPAN_WIN
#if defined(WIN64) || defined(_WIN64) || defined(__WIN64) || defined(__WIN64__)
#ifndef SUANPAN_WIN
#define SUANPAN_WIN
#endif
#endif

#ifdef SUANPAN_WIN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#endif

// SUANPAN_UNIX
#if defined(unix) || defined(__unix__) || defined(__linux__) || defined(linux)
#ifndef SUANPAN_UNIX
#define SUANPAN_UNIX
#endif
#endif

#ifdef SUANPAN_VERSION
#undef SUANPAN_VERSION
#endif
#ifdef SUANPAN_COMPILER
#undef SUANPAN_COMPILER
#endif

// SUANPAN_VERSION SUANPAN_COMPILER
#ifdef __clang__
// __clang__ --> clang
#ifdef SUANPAN_VERSION
#undef SUANPAN_VERSION
#endif
#define SUANPAN_VERSION __VERSION__
#ifdef SUANPAN_COMPILER
#undef SUANPAN_COMPILER
#endif
#define SUANPAN_COMPILER "CLANG"
#define SUANPAN_CLANG
#elif defined(__GNUG__)
// __GNUG__ --> GCC
#define SUANPAN_VERSION __VERSION__
#define SUANPAN_COMPILER "GCC"
#define SUANPAN_GCC
#elif defined(_MSC_BUILD)
// _MSC_BUILD --> MSVC
#define SUANPAN_VERSION _MSC_FULL_VER
#define SUANPAN_COMPILER "MSVC"
#define SUANPAN_MSVC
// unknown pragma 'GCC'
#pragma warning(disable : 4068)
// cuda unused local function
#pragma warning(disable : 4505)
// conditional expression is constant
#pragma warning(disable : 4127)
#elif defined(__ICC)
// __ICC --> Intel C++
#define SUANPAN_VERSION __ICC
#define SUANPAN_COMPILER "INTEL"
#define SUANPAN_INTEL
#ifdef SUANPAN_WIN
#undef SUANPAN_WIN
#endif
#ifndef SUANPAN_UNIX
#define SUANPAN_UNIX
#endif
#elif defined(__ICL)
// __ICL --> Intel C++
#define SUANPAN_VERSION __ICL
#define SUANPAN_COMPILER "INTEL"
#define SUANPAN_INTEL
#ifdef SUANPAN_UNIX
#undef SUANPAN_UNIX
#endif
#ifndef SUANPAN_WIN
#define SUANPAN_WIN
#endif
#endif

// _USRDLL --> MSVC
#ifdef _USRDLL
#ifndef SUANPAN_DLL
#define SUANPAN_DLL
#endif
#endif

#ifdef SUANPAN_WIN
// WIN MSVC GCC IMPORT
#define SUANPAN_IMPORT extern "C" __declspec(dllimport)
// WIN MSVC GCC EXPORT
#define SUANPAN_EXPORT extern "C" __declspec(dllexport)
#elif defined(SUANPAN_UNIX)
// UNIX GCC IMPORT
#define SUANPAN_IMPORT extern "C"
// UNIX GCC EXPORT
#define SUANPAN_EXPORT extern "C"
#else
// EMPTY
#define SUANPAN_IMPORT extern "C"
#define SUANPAN_EXPORT extern "C"
#endif

#ifdef SUANPAN_DLL
SUANPAN_IMPORT bool SUANPAN_PRINT;
SUANPAN_IMPORT bool SUANPAN_VERBOSE;
SUANPAN_IMPORT bool SUANPAN_COLOR;
SUANPAN_IMPORT unsigned SUANPAN_WARNING_COUNT;
SUANPAN_IMPORT unsigned SUANPAN_ERROR_COUNT;
#else
SUANPAN_EXPORT bool SUANPAN_PRINT;
SUANPAN_EXPORT bool SUANPAN_VERBOSE;
SUANPAN_EXPORT bool SUANPAN_COLOR;
SUANPAN_EXPORT unsigned SUANPAN_WARNING_COUNT;
SUANPAN_EXPORT unsigned SUANPAN_ERROR_COUNT;
#endif

inline constexpr auto SUANPAN_EXIT = 1;
inline constexpr auto SUANPAN_SUCCESS = 0;
inline constexpr auto SUANPAN_FAIL = -1;

// TWO IMPLEMENTATIONS
#ifndef SUANPAN_WIN
#define _strcmpi strcasecmp
#endif

#ifdef SUANPAN_MT
#include <oneapi/tbb/parallel_for_each.h>
#include <oneapi/tbb/parallel_sort.h>
#define suanpan_sort tbb::parallel_sort
#define suanpan_for_each tbb::parallel_for_each
#else
#define suanpan_sort std::sort
#define suanpan_for_each std::for_each
#endif

#include <atomic>
#include <iostream>
#include <string>
inline auto& SUANPAN_COUT = std::cout;
inline auto& SUANPAN_CWRN = std::cout;
inline auto& SUANPAN_CERR = std::cout;
inline auto& SUANPAN_CFTL = std::cout;

#define ARMA_COUT_STREAM SUANPAN_COUT
#define ARMA_CERR_STREAM SUANPAN_COUT

#include <armadillo/arma>

using namespace arma;

#ifdef SUANPAN_DISTRIBUTED
#include <mpl/mpl.hpp>

inline auto& comm_world{mpl::environment::comm_world()};
inline const auto comm_rank{comm_world.rank()};
inline const auto comm_size{comm_world.size()};

template<typename T> concept mpl_floating_t = std::is_same_v<T, float> || std::is_same_v<T, double>;
template<typename T> concept mpl_complex_t = std::is_same_v<T, std::complex<typename T::value_type>> && mpl_floating_t<typename T::value_type>;
template<typename T> concept mpl_data_t = mpl_floating_t<T> || mpl_complex_t<T>;

template<typename T> requires std::is_arithmetic_v<T> auto bcast_from_root(T object) {
    comm_world.bcast(0, object);
    return object;
}

template<mpl_data_t T> auto& bcast_from_root(const Mat<T>& object) {
    comm_world.bcast(0, const_cast<T*>(object.memptr()), mpl::contiguous_layout<T>{object.n_elem});
    return object;
}

template<typename T> requires std::is_arithmetic_v<T> auto allreduce(T object) {
    comm_world.allreduce(mpl::plus<T>(), object);
    return object;
}

template<mpl_data_t T> auto& allreduce(const Mat<T>& object) {
    comm_world.allreduce(mpl::plus<T>(), const_cast<T*>(object.memptr()), mpl::contiguous_layout<T>{object.n_elem});
    return object;
}

template<typename T> auto allgather(const std::vector<T>& object) {
    std::vector<unsigned> counts(comm_size);
    comm_world.allgather(static_cast<unsigned>(object.size()), counts.data());

    mpl::contiguous_layouts<T> layouts;
    mpl::displacements displacements(comm_size);
    std::size_t total_size{0};
    for(auto I{0}; I < comm_size; ++I) {
        layouts.push_back(mpl::contiguous_layout<T>{counts[I]});
        displacements[I] = static_cast<MPI_Aint>(total_size * sizeof(T));
        total_size += counts[I];
    }

    std::vector<T> gathered(total_size);
    comm_world.allgatherv(object.data(), mpl::contiguous_layout<T>{object.size()}, gathered.data(), layouts, displacements);
    return gathered;
}

template<mpl_data_t T> auto& reduce(const Mat<T>& object) {
    comm_world.reduce(mpl::plus<T>(), 0, const_cast<T*>(object.memptr()), mpl::contiguous_layout<T>{object.n_elem});
    return object;
}
#else
inline constexpr auto comm_rank{0};
inline constexpr auto comm_size{1};

template<typename T> decltype(auto) bcast_from_root(T&& object) { return std::forward<T>(object); }

template<typename T> decltype(auto) allreduce(T&& object) { return std::forward<T>(object); }

template<typename T> const std::vector<T>& allgather(const std::vector<T>& object) { return object; }

template<typename T> decltype(auto) reduce(T&& object) { return std::forward<T>(object); }
#endif

inline void barrier() {
#ifdef SUANPAN_DISTRIBUTED
    comm_world.barrier();
#endif
}

#include <fmt/color.h>

namespace suanpan {
#ifdef SUANPAN_DLL
    SUANPAN_IMPORT void print_message(std::string&& message, std::ostream& stream);
#else
    SUANPAN_EXPORT void print_message(std::string&& message, std::ostream& stream);
#endif

    inline std::string pattern(const std::string_view header, const std::string_view file_path, const std::string_view format) {
        std::string pattern;

        // ReSharper disable once CppIfCanBeReplacedByConstexprIf
        // ReSharper disable once CppUnreachableCode
        if(comm_size > 1) pattern.append(fmt::format("[P{}] ", comm_rank));

        const auto pos = file_path.find_last_of("/\\");
        pattern.append(fmt::format("[{}] {}:{{}} ~> {}", header, pos == std::string_view::npos ? file_path : file_path.substr(pos + 1), format));

        return pattern;
    }

    template<typename T> T atomic_increment(T& target) noexcept {
#if defined(__cpp_lib_atomic_ref) && __cpp_lib_atomic_ref >= 201806L
        return std::atomic_ref<T>(target).fetch_add(1, std::memory_order_relaxed);
#elif defined(__GNUC__) || defined(__clang__)
        return __atomic_fetch_add(&target, 1, __ATOMIC_RELAXED);
#else
        static_assert(sizeof(target) == 0, "atomic_increment requires std::atomic_ref or GCC/Clang __atomic_fetch_add");
        return 0U;
#endif
    }

    template<typename T> T atomic_load(T& target) noexcept {
#if defined(__cpp_lib_atomic_ref) && __cpp_lib_atomic_ref >= 201806L
        return std::atomic_ref<T>(target).load(std::memory_order_relaxed);
#elif defined(__GNUC__) || defined(__clang__)
        return __atomic_load_n(&target, __ATOMIC_RELAXED);
#else
        static_assert(sizeof(target) == 0, "atomic_load requires std::atomic_ref or GCC/Clang __atomic_load_n");
        return 0U;
#endif
    }

    template<typename T> void atomic_store(T& target, const T value) noexcept {
#if defined(__cpp_lib_atomic_ref) && __cpp_lib_atomic_ref >= 201806L
        std::atomic_ref<T>(target).store(value, std::memory_order_relaxed);
#elif defined(__GNUC__) || defined(__clang__)
        __atomic_store_n(&target, value, __ATOMIC_RELAXED);
#else
        static_assert(sizeof(target) == 0, "atomic_store requires std::atomic_ref or GCC/Clang __atomic_store_n");
#endif
    }

    template<typename... T> void debug(const std::string_view file_name, const int line, const std::string_view format_str, const T&... args) {
        if(!SUANPAN_VERBOSE || !SUANPAN_PRINT) return;
        if(SUANPAN_COLOR) print_message(fmt::vformat(fg(fmt::color::sky_blue), pattern("DEBUG", file_name, format_str), fmt::make_format_args(line, args...)), SUANPAN_COUT);
        else print_message(fmt::vformat(pattern("DEBUG", file_name, format_str), fmt::make_format_args(line, args...)), SUANPAN_COUT);
    }

    template<typename... T> void warning(const std::string_view file_name, const int line, const std::string_view format_str, const T&... args) {
        // ReSharper disable once CppExpressionWithoutSideEffects
        atomic_increment(SUANPAN_WARNING_COUNT);
        if(!SUANPAN_PRINT) return;
        if(SUANPAN_COLOR) print_message(fmt::vformat(fg(fmt::color::gold), pattern("WARNING", file_name, format_str), fmt::make_format_args(line, args...)), SUANPAN_CWRN);
        else print_message(fmt::vformat(pattern("WARNING", file_name, format_str), fmt::make_format_args(line, args...)), SUANPAN_CWRN);
    }

    template<typename... T> void error(const std::string_view file_name, const int line, const std::string_view format_str, const T&... args) {
        // ReSharper disable once CppExpressionWithoutSideEffects
        atomic_increment(SUANPAN_ERROR_COUNT);
        if(!SUANPAN_PRINT) return;
        if(SUANPAN_COLOR) print_message(fmt::vformat(fg(fmt::color::crimson), pattern("ERROR", file_name, format_str), fmt::make_format_args(line, args...)), SUANPAN_CERR);
        else print_message(fmt::vformat(pattern("ERROR", file_name, format_str), fmt::make_format_args(line, args...)), SUANPAN_CERR);
    }

    template<typename... T> void fatal(const std::string_view file_name, const int line, const std::string_view format_str, const T&... args) {
        if(!SUANPAN_PRINT) return;
        if(SUANPAN_COLOR) print_message(fmt::vformat(fg(fmt::color::deep_pink), pattern("FATAL", file_name, format_str), fmt::make_format_args(line, args...)), SUANPAN_CFTL);
        else print_message(fmt::vformat(pattern("FATAL", file_name, format_str), fmt::make_format_args(line, args...)), SUANPAN_CFTL);
    }

    template<typename... T> void info(const std::string_view format_sv, const T&... args) {
        if(!SUANPAN_PRINT) return;
        if(SUANPAN_COLOR) print_message(fmt::vformat(fg(fmt::color::spring_green), format_sv, fmt::make_format_args(args...)), SUANPAN_COUT);
        else print_message(fmt::vformat(format_sv, fmt::make_format_args(args...)), SUANPAN_COUT);
    }

    template<typename... T> std::string format(const std::string_view format_str, const T&... args) { return fmt::vformat(format_str, fmt::make_format_args(args...)); }

    template<typename T> std::string format(const Col<T>& in_vec) {
        std::string output;
        if constexpr(std::is_floating_point_v<T>)
            for(const auto I : in_vec) output.append(format(" {: 1.4e}", I));
        else
            for(const auto I : in_vec) output.append(format(" {:6d}", I));
        output.push_back('\n');
        return output;
    }

    template<typename T> void info(const Col<T>& in_vec) {
        if(!SUANPAN_PRINT) return;
        if(SUANPAN_COLOR) print_message(fmt::format(fg(fmt::color::spring_green), "{}", format(in_vec)), SUANPAN_COUT);
        else print_message(format(in_vec), SUANPAN_COUT);
    }

    template<typename T> void info(const std::string_view format_sv, const Col<T>& in_vec) {
        if(!SUANPAN_PRINT) return;
        std::string output{format(format_sv)};
        if(format_sv.back() != '\t' && format_sv.back() != '\n') output += '\n';
        output += format(in_vec);
        if(SUANPAN_COLOR) print_message(fmt::format(fg(fmt::color::spring_green), "{}", output), SUANPAN_COUT);
        else print_message(std::move(output), SUANPAN_COUT);
    }

    template<typename... T> void highlight(const std::string_view format_sv, const T&... args) {
        if(!SUANPAN_PRINT) return;
        if(SUANPAN_COLOR) print_message(fmt::vformat(fg(fmt::color::cyan), format_sv, fmt::make_format_args(args...)), SUANPAN_COUT);
        else print_message(fmt::vformat(format_sv, fmt::make_format_args(args...)), SUANPAN_COUT);
    }
} // namespace suanpan

template<std::invocable F> auto suanpan_assert([[maybe_unused]] F&& handler) {
#ifdef SUANPAN_DEBUG
    std::forward<F>(handler)();
#endif
}

#define suanpan_info suanpan::info
#define suanpan_highlight suanpan::highlight
#define suanpan_debug(...) suanpan::debug(__FILE__, __LINE__, ##__VA_ARGS__)
#define suanpan_warning(...) suanpan::warning(__FILE__, __LINE__, ##__VA_ARGS__)
#define suanpan_error(...) suanpan::error(__FILE__, __LINE__, ##__VA_ARGS__)
#define suanpan_fatal(...) suanpan::fatal(__FILE__, __LINE__, ##__VA_ARGS__)

#include <memory>
#include <ranges>

using std::shared_ptr;
using std::unique_ptr;

template<class T> concept sp_d = std::is_same_v<T, float> || std::is_same_v<T, double>;
template<class T> concept sp_i = std::is_integral_v<T>;

template<typename T, typename U> concept is_arma_mat = sp_d<T> && (std::is_convertible_v<std::remove_cvref_t<U>, Mat<T>> || std::is_convertible_v<std::remove_cvref_t<U>, SpMat<T>>);

namespace suanpan {
    template<class Container, class Handler> requires requires(Container& x) { x.begin(); x.end(); } void for_all(Container& target, Handler&& func) {
        suanpan_for_each(target.begin(), target.end(), std::forward<Handler>(func));
    }

    template<typename T, typename U> requires std::same_as<std::remove_cvref_t<U>, std::vector<T>> std::vector<T>& append_to(std::vector<T>& a, U&& b) {
        a.reserve(a.size() + b.size());

        if constexpr(std::is_rvalue_reference_v<U&&> && !std::is_const_v<std::remove_reference_t<U>>) a.insert(a.end(), std::make_move_iterator(b.begin()), std::make_move_iterator(b.end()));
        else a.insert(a.end(), b.begin(), b.end());

        return a;
    }

    template<std::integral T, std::ranges::input_range R> requires std::convertible_to<std::ranges::range_value_t<R>, T> std::vector<T>& append_to(std::vector<T>& a, const R& b) {
        if constexpr(std::ranges::sized_range<R>) a.reserve(a.size() + std::ranges::size(b));
        auto casted_view = b | std::views::transform([](auto val) { return static_cast<T>(val); });
        a.insert(a.end(), casted_view.begin(), casted_view.end());
        return a;
    }

    template<typename T1> [[nodiscard]] enable_if2<is_arma_type<T1>::value, typename T1::pod_type>::result inf_norm(const T1& X) { return arma::norm(X, "inf"); }
} // namespace suanpan

//! @}
