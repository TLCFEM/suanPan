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
 * @class graph
 * @brief A compact CSR graph together with graph ordering and coloring algorithms.
 *
 * The graph is undirected: each edge must be stored in both adjacency lists.
 * Self-loops are permitted. The coloring algorithms ignore them, while RCM simply
 * does not visit a vertex twice.
 *
 * @author tlc
 * @date 06/12/2026
 * @version 0.1.0
 * @file graph.hpp
 * @addtogroup Utility
 * @{
 */

#ifndef GRAPH_HPP
#define GRAPH_HPP

#include <Toolbox/utility.h>
#include <algorithm>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <suanPan.h>
#include <vector>

namespace suanpan {
    template<std::unsigned_integral T> class graph;
}

namespace suanpan::detail {
    inline constexpr auto PARALLEL_THRESHOLD = 8192U;

    template<typename T, typename F> void each(const T N, F&& FN) {
        // Avoid parallel scheduling overhead for small workloads.
        if(N < PARALLEL_THRESHOLD) {
            for(T I = 0; I < N; ++I) FN(I);
            return;
        }
        suanpan::for_each(N, std::forward<F>(FN));
    }

    inline std::uint64_t mix_priority(const std::uint64_t I) {
        auto X = I + 0x9E3779B97F4A7C15ULL;
        X = (X ^ (X >> 30U)) * 0xBF58476D1CE4E5B9ULL;
        X = (X ^ (X >> 27U)) * 0x94D049BB133111EBULL;
        return X ^ (X >> 31U);
    }

    template<std::unsigned_integral T> std::vector<std::vector<T>> to_color_map(const std::span<const T> color) {
        auto number_color = T{0};
        for(const auto C : color) number_color = std::max(number_color, static_cast<T>(C + 1));

        std::vector<std::vector<T>> color_map(number_color);
        for(auto I = std::size_t{0}; I < color.size(); ++I) color_map[color[I]].push_back(static_cast<T>(I));

        return color_map;
    }

    template<std::unsigned_integral T> T bfs_levels(const graph<T>& graph, const T root, std::vector<T>& level, std::vector<char>& visited) {
        std::ranges::fill(visited, false);

        visited[root] = true;
        level.assign(1, root);

        std::vector<T> next;
        auto depth = T{1};

        while(true) {
            next.clear();
            for(const auto parent : level)
                for(const auto child : graph[parent]) {
                    if(child == parent || visited[child]) continue;
                    visited[child] = true;
                    next.push_back(child);
                }
            if(next.empty()) break;
            level.swap(next);
            ++depth;
        }

        return depth;
    }
} // namespace suanpan::detail

namespace suanpan {
    template<std::unsigned_integral T = unsigned> class graph {
    public:
        std::vector<T> off; // size n + 1
        std::vector<T> idx; // neighbour indices

        graph() = default;
        // Create N isolated vertices with no neighbours.
        explicit graph(const T N)
            : off(static_cast<std::size_t>(N) + 1, T{0}) {}

        [[nodiscard]] T size() const { return off.empty() ? T{0} : static_cast<T>(off.size()) - 1; }
        [[nodiscard]] bool empty() const { return 0 == size(); }

        template<std::unsigned_integral U> [[nodiscard]] T degree(const U I) const { return off[I + 1] - off[I]; }

        // Precondition: I < size().
        template<std::unsigned_integral U> [[nodiscard]] std::span<const T> operator[](const U I) const { return std::span<const T>(idx).subspan(off[I], degree(I)); }

        [[nodiscard]] std::vector<T> degrees() const;

        /**
         * @brief Build a graph from adjacency lists.
         *
         * Each row is sorted and deduplicated. Passing an rvalue avoids one copy.
         * Every neighbour index must lie in `[0, adjacency.size())`.
         */
        [[nodiscard]] static graph from_adjacency(std::vector<std::vector<T>> adjacency);
    };

    /**
     * @brief Reverse Cuthill--McKee reordering.
     * @return A permutation in which entry `i` stores the old index placed at `i`.
     */
    template<std::unsigned_integral T> [[nodiscard]] uvec rcm(const graph<T>&);

    /**
     * @brief Maximal independent-set (Welsh--Powell) coloring.
     * @return Color classes, each storing vertex indices.
     */
    template<std::unsigned_integral T> [[nodiscard]] std::vector<std::vector<T>> color_mis(const graph<T>&);

    /**
     * @brief Parallel Jones--Plassmann coloring.
     * @return Color classes, each storing vertex indices.
     */
    template<std::unsigned_integral T> [[nodiscard]] std::vector<std::vector<T>> color_jp(const graph<T>&);

    template<std::unsigned_integral T> std::vector<T> graph<T>::degrees() const {
        const auto num_node = size();

        std::vector<T> degree_list(num_node);
        detail::each(num_node, [&](const T I) { degree_list[I] = degree(I); });

        return degree_list;
    }

    template<std::unsigned_integral T> graph<T> graph<T>::from_adjacency(std::vector<std::vector<T>> adjacency) {
        const auto num_node = static_cast<T>(adjacency.size());

        graph<T> result;
        result.off.resize(num_node + 1, T{0});

        detail::each(num_node, [&](const T I) {
            auto& row = adjacency[I];
            std::ranges::sort(row);
            row.erase(std::ranges::unique(row).begin(), row.end());
            result.off[I + 1] = static_cast<T>(row.size());
        });

        for(T I = 0; I < num_node; ++I) result.off[I + 1] += result.off[I];

        result.idx.resize(result.off.back());
        detail::each(num_node, [&](const T I) { std::ranges::copy(adjacency[I], result.idx.begin() + static_cast<std::ptrdiff_t>(result.off[I])); });

        return result;
    }

    template<std::unsigned_integral T> uvec rcm(const graph<T>& graph) {
        const auto num_node = graph.size();

        uvec permutation(num_node, fill::none);
        if(0 == num_node) return permutation;

        const auto degree_list = graph.degrees();

        const auto by_degree = [&](const T A, const T B) { return degree_list[A] < degree_list[B] || (degree_list[A] == degree_list[B] && A < B); };

        std::vector<T> order(num_node);
        std::iota(order.begin(), order.end(), T{0});
        std::ranges::sort(order, by_degree);

        // GPS pseudo-peripheral vertex search.
        auto root = order.front();
        auto depth = T{0};

        std::vector<T> level;
        std::vector<char> visited(num_node, false);

        while(true) {
            const auto current_depth = detail::bfs_levels(graph, root, level, visited);
            if(current_depth <= depth) break;
            depth = current_depth;
            root = *std::ranges::min_element(level, by_degree);
        }

        // Cuthill--McKee traversal, neighbours are visited in increasing degree.
        std::ranges::fill(visited, false);

        std::vector<T> queue;
        std::vector<T> next;
        queue.reserve(num_node);
        next.reserve(num_node);

        auto position = uword{0};
        auto traverse = [&](const T start) {
            queue.assign(1, start);
            visited[start] = true;

            for(auto head = std::size_t{0}; head < queue.size(); ++head) {
                const auto node = queue[head];
                permutation(position++) = node;

                next.clear();
                for(const auto child : graph[node]) {
                    if(child == node || visited[child]) continue;
                    visited[child] = true;
                    next.push_back(child);
                }

                std::ranges::sort(next, by_degree);
                queue.insert(queue.end(), next.begin(), next.end());
            }
        };

        traverse(root);
        for(const auto node : order)
            if(!visited[node]) traverse(node);

        // RCM is the reverse of the Cuthill--McKee ordering.
        std::ranges::reverse(permutation);

        return permutation;
    }

    template<std::unsigned_integral T> std::vector<std::vector<T>> color_mis(const graph<T>& graph) {
        const auto num_node = graph.size();
        if(0 == num_node) return {};

        const auto degree_list = graph.degrees();

        std::vector<T> order(num_node);
        std::iota(order.begin(), order.end(), T{0});
        std::ranges::sort(order, [&](const T A, const T B) { return degree_list[A] > degree_list[B] || (degree_list[A] == degree_list[B] && A < B); });

        std::vector<T> color(num_node, num_node);
        std::vector<T> mark(num_node, T{0});

        auto stamp = T{0};
        for(const auto node : order) {
            ++stamp;
            for(const auto neighbour : graph[node])
                if(const auto C = color[neighbour]; C < num_node) mark[C] = stamp;

            auto C = T{0};
            while(C < num_node && mark[C] == stamp) ++C;
            color[node] = C;
        }

        return detail::to_color_map<T>(color);
    }

    template<std::unsigned_integral T> std::vector<std::vector<T>> color_jp(const graph<T>& graph) {
        const auto num_node = graph.size();
        if(0 == num_node) return {};

        std::vector<T> color(num_node, num_node);
        std::vector<std::uint64_t> priority(num_node);
        detail::each(num_node, [&](const T I) { priority[I] = detail::mix_priority(I); });

        std::vector<char> is_max(num_node);
        std::vector<T> maxima;
        maxima.reserve(num_node);

        auto num_colored = T{0};
        while(num_colored < num_node) {
            detail::each(num_node, [&](const T I) {
                if(color[I] != num_node) {
                    is_max[I] = 0;
                    return;
                }

                const auto my_priority = priority[I];
                for(const auto J : graph[I]) {
                    if(J == I || color[J] != num_node) continue;
                    if(const auto other = priority[J]; other > my_priority || (other == my_priority && J < I)) {
                        is_max[I] = 0;
                        return;
                    }
                }

                is_max[I] = 1;
            });

            maxima.clear();
            for(T I = 0; I < num_node; ++I)
                if(is_max[I]) maxima.push_back(I);

            // Priorities form a strict total order, so this is unreachable.
            if(maxima.empty()) break;

            detail::each(maxima.size(), [&](const auto I) {
                const auto node = maxima[I];

                auto C = T{0};
                while(true) {
                    auto occupied = false;
                    for(const auto J : graph[node])
                        if(color[J] == C) {
                            occupied = true;
                            break;
                        }
                    if(!occupied) break;
                    ++C;
                }

                color[node] = C;
            });

            num_colored += static_cast<T>(maxima.size());
        }

        return detail::to_color_map<T>(color);
    }
} // namespace suanpan

#endif

//! @}
