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
#include <atomic>
#include <concepts>
#include <cstddef>
#include <numeric>
#include <span>
#include <utility>
#include <vector>

namespace suanpan {
    namespace detail {
        inline constexpr auto PARALLEL_THRESHOLD = 8192U;

        template<typename T, typename F> void each(const T N, F&& FN) {
            if(N < PARALLEL_THRESHOLD)
                for(T I = 0; I < N; ++I) FN(I);
            else suanpan::for_each(N, std::forward<F>(FN));
        }
    } // namespace detail

    template<std::unsigned_integral T> struct graph {
        std::vector<T> off; // size n + 1
        std::vector<T> idx; // neighbour indices

        graph() = default;
        explicit graph(const T N)
            : off(static_cast<std::size_t>(N) + 1, T{0}) {}

        [[nodiscard]] T size() const { return off.empty() ? T{0} : static_cast<T>(off.size()) - 1; }
        [[nodiscard]] bool empty() const { return 0 == size(); }

        template<std::integral U> [[nodiscard]] T degree(const U I) const { return off[I + 1] - off[I]; }

        template<std::integral U> [[nodiscard]] std::span<const T> operator[](const U I) const { return std::span<const T>(idx).subspan(off[I], degree(I)); }

        [[nodiscard]] std::vector<T> degrees() const {
            const auto num_node = size();

            std::vector<T> degree_list(num_node);
            detail::each(num_node, [&](const T I) { degree_list[I] = degree(I); });

            return degree_list;
        }

        /**
         * @brief Build a graph from adjacency lists.
         *
         * Each row is sorted and deduplicated. Passing an rvalue avoids one copy.
         * Every neighbour index must lie in `[0, adjacency.size())`.
         */
        [[nodiscard]] static graph from_adjacency(std::vector<std::vector<T>> adjacency) {
            const auto num_node = static_cast<T>(adjacency.size());

            graph result;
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
    };

    namespace detail {
        template<std::unsigned_integral T> struct incidence {
            std::vector<T> off;
            std::vector<T> edge;
            std::vector<T> vertex;

            [[nodiscard]] T rank(const T I) const { return vertex.empty() ? I : static_cast<T>(std::lower_bound(vertex.cbegin(), vertex.cend(), I) - vertex.cbegin()); }
        };

        // Dense counting sort for compact ids, sorted pairs otherwise.
        template<std::unsigned_integral T> incidence<T> build_incidence(const std::vector<T>& edge_off, const std::vector<T>& edge_idx, const T num_vertex) {
            incidence<T> result;

            const auto num_edge = edge_off.empty() ? T{0} : static_cast<T>(edge_off.size()) - 1;
            if(0 == num_edge || edge_idx.empty() || 0 == num_vertex) return result;

            const auto num_entry = static_cast<std::size_t>(edge_idx.size());

            if(static_cast<std::size_t>(num_vertex) <= std::max<std::size_t>(std::size_t{1} << 20U, 4 * num_entry)) {
                result.off.assign(static_cast<std::size_t>(num_vertex) + 1, T{0});

                std::vector<std::atomic<T>> count(num_vertex);
                each(num_vertex, [&](const T I) { count[I].store(0, std::memory_order_relaxed); });
                each(num_edge, [&](const T I) {
                    for(T K = edge_off[I]; K < edge_off[I + 1]; ++K) count[edge_idx[K]].fetch_add(1, std::memory_order_relaxed);
                });

                for(T I = 0; I < num_vertex; ++I) result.off[I + 1] = result.off[I] + count[I].load(std::memory_order_relaxed);

                result.edge.resize(result.off.back());

                std::vector<std::atomic<T>> cursor(num_vertex);
                each(num_vertex, [&](const T I) { cursor[I].store(result.off[I], std::memory_order_relaxed); });
                each(num_edge, [&](const T I) {
                    for(T K = edge_off[I]; K < edge_off[I + 1]; ++K) {
                        const auto J = edge_idx[K];
                        result.edge[cursor[J].fetch_add(1, std::memory_order_relaxed)] = I;
                    }
                });

                return result;
            }

            std::vector<std::pair<T, T>> pair(num_entry);
            each(num_edge, [&](const T I) {
                for(T K = edge_off[I]; K < edge_off[I + 1]; ++K) pair[K] = {edge_idx[K], I};
            });
            suanpan_sort(pair.begin(), pair.end());

            result.off.emplace_back(0);
            for(std::size_t I = 0; I < pair.size();) {
                auto J = I + 1;
                while(J < pair.size() && pair[J].first == pair[I].first) ++J;
                result.vertex.emplace_back(pair[I].first);
                result.off.emplace_back(static_cast<T>(J));
                I = J;
            }

            result.edge.resize(num_entry);
            std::ranges::transform(pair, result.edge.begin(), [](const auto& item) { return item.second; });

            return result;
        }
    } // namespace detail

    // Hyperedges sharing a vertex become adjacent.
    template<std::unsigned_integral T> graph<T> clique_graph(const std::vector<T>& edge_off, const std::vector<T>& edge_idx, const T num_vertex) {
        const auto num_edge = edge_off.empty() ? T{0} : static_cast<T>(edge_off.size()) - 1;
        if(0 == num_edge || 0 == num_vertex) return {};
        if(edge_idx.empty()) return graph<T>(num_edge);

        const auto incidence = detail::build_incidence(edge_off, edge_idx, num_vertex);

        std::vector<std::vector<T>> adjacency(num_edge);
        detail::each(num_edge, [&](const T I) {
            auto& row = adjacency[I];

            std::size_t total{0};
            for(T K = edge_off[I]; K < edge_off[I + 1]; ++K) {
                const auto R = incidence.rank(edge_idx[K]);
                total += incidence.off[R + 1] - incidence.off[R];
            }
            row.reserve(total);

            for(T K = edge_off[I]; K < edge_off[I + 1]; ++K) {
                const auto R = incidence.rank(edge_idx[K]);
                row.insert(row.end(), incidence.edge.cbegin() + incidence.off[R], incidence.edge.cbegin() + incidence.off[R + 1]);
            }
        });

        return graph<T>::from_adjacency(std::move(adjacency));
    }

    // Vertices sharing a hyperedge become adjacent.
    template<std::unsigned_integral T> graph<T> incidence_graph(const std::vector<T>& edge_off, const std::vector<T>& edge_idx, const T num_vertex) {
        if(0 == num_vertex) return {};
        if(edge_idx.empty()) return graph<T>(num_vertex);

        const auto incidence = detail::build_incidence(edge_off, edge_idx, num_vertex);

        std::vector<std::vector<T>> adjacency(num_vertex);
        detail::each(static_cast<T>(incidence.off.size()) - 1, [&](const T I) {
            auto& row = adjacency[incidence.vertex.empty() ? I : incidence.vertex[I]];

            std::size_t total{0};
            for(T K = incidence.off[I]; K < incidence.off[I + 1]; ++K) total += edge_off[incidence.edge[K] + 1] - edge_off[incidence.edge[K]];
            row.reserve(total);

            for(T K = incidence.off[I]; K < incidence.off[I + 1]; ++K) {
                const auto E = incidence.edge[K];
                row.insert(row.end(), edge_idx.cbegin() + edge_off[E], edge_idx.cbegin() + edge_off[E + 1]);
            }
        });

        return graph<T>::from_adjacency(std::move(adjacency));
    }

    namespace detail {
        inline std::uint64_t mix_priority(const std::uint64_t I) {
            auto X = I + 0x9E3779B97F4A7C15ULL;
            X = (X ^ (X >> 30U)) * 0xBF58476D1CE4E5B9ULL;
            X = (X ^ (X >> 27U)) * 0x94D049BB133111EBULL;
            return X ^ (X >> 31U);
        }

        template<std::unsigned_integral T> std::vector<std::vector<T>> to_color_map(const std::span<const T> color) {
            std::vector<std::vector<T>> color_map(color.empty() ? T{0} : static_cast<T>(*std::ranges::max_element(color) + 1));
            for(auto I = std::size_t{0}; I < color.size(); ++I) color_map[color[I]].push_back(static_cast<T>(I));
            return color_map;
        }

        template<std::unsigned_integral T> T bfs_levels(const graph<T>& graph, const T root, std::vector<T>& level, std::vector<char>& visited) {
            std::ranges::fill(visited, false);

            visited[root] = true;
            level.assign(1, root);

            std::vector<T> next;
            T depth{1};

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
    } // namespace detail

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
        T depth{0};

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

        T stamp{0};
        for(const auto node : order) {
            ++stamp;
            for(const auto neighbour : graph[node])
                if(const auto C = color[neighbour]; C < num_node) mark[C] = stamp;

            T C{0};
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

        T num_colored{0};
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

                T C{0};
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
