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

#include "graph.h"

#include <Toolbox/container.h>
#include <Toolbox/utility.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>

namespace {
    constexpr auto PARALLEL_THRESHOLD = 8192U;

    template<typename T, typename F> void each(const T N, F&& FN) {
        // Avoid parallel scheduling overhead for small workloads.
        if(N < PARALLEL_THRESHOLD) {
            for(T I = 0; I < N; ++I) FN(I);
            return;
        }
        suanpan::for_each(N, std::forward<F>(FN));
    }

    std::uint64_t mix_priority(const std::uint64_t I) {
        auto X = I + 0x9E3779B97F4A7C15ULL;
        X = (X ^ (X >> 30U)) * 0xBF58476D1CE4E5B9ULL;
        X = (X ^ (X >> 27U)) * 0x94D049BB133111EBULL;
        return X ^ (X >> 31U);
    }

    std::vector<std::vector<unsigned>> to_color_map(const std::span<const unsigned> color) {
        auto number_color = 0u;
        for(const auto C : color) number_color = std::max(number_color, C + 1);

        std::vector<std::vector<unsigned>> color_map(number_color);
        for(auto I = 0u; I < color.size(); ++I) color_map[color[I]].push_back(I);

        return color_map;
    }

    unsigned bfs_levels(const suanpan::csr_graph& graph, const unsigned root, std::vector<unsigned>& level, std::vector<char>& visited) {
        std::ranges::fill(visited, false);

        visited[root] = true;
        level.assign(1, root);

        std::vector<unsigned> next;
        auto depth = 1u;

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
} // namespace

namespace suanpan {
    std::vector<unsigned> csr_graph::degrees() const {
        const auto num_node = size();

        std::vector<unsigned> degree_list(num_node);
        each(num_node, [&](const unsigned I) { degree_list[I] = degree(I); });

        return degree_list;
    }

    csr_graph csr_graph::from_adjacency(std::vector<std::vector<unsigned>> adjacency) {
        const auto num_node = static_cast<unsigned>(adjacency.size());

        csr_graph graph;
        graph.off.resize(num_node + 1, 0);

        each(num_node, [&](const unsigned I) {
            auto& row = adjacency[I];
            std::ranges::sort(row);
            row.erase(std::ranges::unique(row).begin(), row.end());
            graph.off[I + 1] = static_cast<unsigned>(row.size());
        });

        for(auto I = 0u; I < num_node; ++I) graph.off[I + 1] += graph.off[I];

        graph.idx.resize(graph.off.back());
        each(num_node, [&](const unsigned I) { std::ranges::copy(adjacency[I], graph.idx.begin() + static_cast<std::ptrdiff_t>(graph.off[I])); });

        return graph;
    }

    uvec rcm(const csr_graph& graph) {
        const auto num_node = graph.size();

        uvec permutation(num_node, fill::none);
        if(0 == num_node) return permutation;

        const auto degree_list = graph.degrees();

        const auto by_degree = [&](const unsigned A, const unsigned B) { return degree_list[A] < degree_list[B] || (degree_list[A] == degree_list[B] && A < B); };

        std::vector<unsigned> order(num_node);
        std::iota(order.begin(), order.end(), 0u);
        std::ranges::sort(order, by_degree);

        // GPS pseudo-peripheral vertex search.
        auto root = order.front();
        auto depth = 0u;

        std::vector<unsigned> level;
        std::vector<char> visited(num_node, false);

        while(true) {
            const auto current_depth = bfs_levels(graph, root, level, visited);
            if(current_depth <= depth) break;
            depth = current_depth;
            root = *std::ranges::min_element(level, by_degree);
        }

        // Cuthill--McKee traversal, neighbours are visited in increasing degree.
        std::ranges::fill(visited, false);

        std::vector<unsigned> queue;
        std::vector<unsigned> next;
        queue.reserve(num_node);
        next.reserve(num_node);

        auto position = uword{0};
        auto traverse = [&](const unsigned start) {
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

    std::vector<std::vector<unsigned>> color_mis(const csr_graph& graph) {
        const auto num_node = graph.size();
        if(0 == num_node) return {};

        const auto degree_list = graph.degrees();

        std::vector<unsigned> order(num_node);
        std::iota(order.begin(), order.end(), 0u);
        std::ranges::sort(order, [&](const unsigned A, const unsigned B) { return degree_list[A] > degree_list[B] || (degree_list[A] == degree_list[B] && A < B); });

        std::vector<unsigned> color(num_node, num_node);
        std::vector<unsigned> mark(num_node, 0);

        auto stamp = 0u;
        for(const auto node : order) {
            ++stamp;
            for(const auto neighbour : graph[node])
                if(const auto C = color[neighbour]; C < num_node) mark[C] = stamp;

            auto C = 0u;
            while(C < num_node && mark[C] == stamp) ++C;
            color[node] = C;
        }

        return to_color_map(color);
    }

    std::vector<std::vector<unsigned>> color_jp(const csr_graph& graph) {
        const auto num_node = graph.size();
        if(0 == num_node) return {};

        std::vector<unsigned> color(num_node, num_node);
        std::vector<std::uint64_t> priority(num_node);
        each(num_node, [&](const unsigned I) { priority[I] = mix_priority(I); });

        std::vector<char> is_max(num_node);
        std::vector<unsigned> maxima;
        maxima.reserve(num_node);

        auto num_colored = 0u;
        while(num_colored < num_node) {
            each(num_node, [&](const unsigned I) {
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
            for(auto I = 0u; I < num_node; ++I)
                if(is_max[I]) maxima.push_back(I);

            // Priorities form a strict total order, so this is unreachable.
            if(maxima.empty()) break;

            each(maxima.size(), [&](const auto I) {
                const auto node = maxima[I];

                auto C = 0u;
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

            num_colored += static_cast<unsigned>(maxima.size());
        }

        return to_color_map(color);
    }
} // namespace suanpan
