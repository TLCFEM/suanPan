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
 * The graph is undirected and built from connectivity cliques. Rows are deduplicated
 * but not sorted. Self-loops are permitted. The coloring algorithms ignore them, while
 * RCM simply does not visit a vertex twice.
 *
 * @author tlc
 * @date 06/12/2026
 * @version 0.1.0
 * @file graph.hpp
 * @addtogroup Utility
 * @{
 */

#pragma once

#include <Toolbox/utility.h>
#include <algorithm>
#include <cstddef>
#include <numeric>
#include <span>
#include <utility>
#include <vector>

namespace suanpan {
    template<std::unsigned_integral T> struct graph {
        std::vector<T> offsets, neighbours;

        graph() = default;
        explicit graph(const T num_node)
            : offsets(static_cast<std::size_t>(num_node) + 1, T{0}) {}

        [[nodiscard]] T size() const { return offsets.empty() ? T{0} : static_cast<T>(offsets.size()) - 1; }
        [[nodiscard]] bool empty() const { return 0 == size(); }

        template<std::integral U> [[nodiscard]] T degree(const U node) const { return offsets[node + 1] - offsets[node]; }

        template<std::integral U> [[nodiscard]] std::span<const T> operator[](const U node) const { return std::span<const T>(neighbours).subspan(offsets[node], degree(node)); }

        [[nodiscard]] std::vector<T> degrees() const {
            const auto num_node = size();

            std::vector<T> degree_list(num_node);
            suanpan::for_each<1024>(num_node, [&](const T node) { degree_list[node] = degree(node); });

            return degree_list;
        }

        /**
         * @brief Build a graph from connectivity cliques given in compressed sparse row form.
         *
         * `clique_offsets` holds one more entry than the number of cliques, starts at zero and ends
         * at `clique_indices.size()`. Each clique connects all of its entries. Rows are deduplicated
         * but not sorted. Every clique entry must lie in `[0, num_node)`.
         */
        [[nodiscard]] static graph from_cliques(const std::vector<T>& clique_offsets, const std::vector<T>& clique_indices, const T num_node) {
            graph result;
            result.offsets.resize(static_cast<std::size_t>(num_node) + 1, T{0});

            if(0 == num_node) return result;

            std::vector<T> incidence_offsets(result.offsets), incidence;
            for(const auto neighbour : clique_indices) ++incidence_offsets[static_cast<T>(neighbour) + 1];
            for(T node{0}; node < num_node; ++node) incidence_offsets[node + 1] += incidence_offsets[node];

            incidence.resize(incidence_offsets.back());
            std::vector<T> incidence_cursor(incidence_offsets.cbegin(), incidence_offsets.cend() - 1);
            for(std::size_t clique{0}; clique + 1 < clique_offsets.size(); ++clique)
                for(auto position = clique_offsets[clique]; position < clique_offsets[clique + 1]; ++position) incidence[incidence_cursor[clique_indices[position]]++] = static_cast<T>(clique);

            std::vector<T> stamp(num_node, ~T{0});

            for(T row{0}; row < num_node; ++row) {
                auto& row_size = result.offsets[row + 1];
                for(T position = incidence_offsets[row]; position < incidence_offsets[row + 1]; ++position) {
                    const auto clique = incidence[position];
                    for(auto entry = clique_offsets[clique]; entry < clique_offsets[clique + 1]; ++entry)
                        if(const auto target = clique_indices[entry]; stamp[target] != row) {
                            stamp[target] = row;
                            ++row_size;
                        }
                }
            }

            for(T node{0}; node < num_node; ++node) result.offsets[node + 1] += result.offsets[node];
            result.neighbours.resize(result.offsets.back());

            std::ranges::fill(stamp, ~T{0});

            for(T row{0}; row < num_node; ++row) {
                auto position = result.offsets[row];
                for(T entry = incidence_offsets[row]; entry < incidence_offsets[row + 1]; ++entry) {
                    const auto clique = incidence[entry];
                    for(auto clique_entry = clique_offsets[clique]; clique_entry < clique_offsets[clique + 1]; ++clique_entry)
                        if(const auto target = clique_indices[clique_entry]; stamp[target] != row) {
                            stamp[target] = row;
                            result.neighbours[position++] = target;
                        }
                }
            }

            return result;
        }
    };

    namespace detail {
        template<std::unsigned_integral T> std::vector<std::vector<T>> to_color_map(const std::span<const T> color) {
            std::vector<std::vector<T>> color_map(color.empty() ? T{0} : static_cast<T>(*std::ranges::max_element(color) + 1));
            for(std::size_t node{0}; node < color.size(); ++node) color_map[color[node]].push_back(static_cast<T>(node));
            return color_map;
        }

        /**
         * @brief Compute the level structure rooted at `root`.
         *
         * @return The depth (eccentricity of `root`) and the width, that is the size of the
         * largest level. A narrow level structure bounds the bandwidth of any ordering that
         * numbers the levels consecutively, see Gibbs, Poole and Stockmeyer.
         */
        template<std::unsigned_integral T> std::pair<T, T> bfs_levels(const graph<T>& adjacency, const T root, std::vector<T>& frontier, std::vector<char>& visited) {
            std::ranges::fill(visited, false);

            visited[root] = true;
            frontier.assign(1, root);

            std::vector<T> next_frontier;
            T depth{1};
            std::size_t width{1};

            while(true) {
                next_frontier.clear();
                for(const auto parent : frontier)
                    for(const auto child : adjacency[parent]) {
                        if(child == parent || visited[child]) continue;
                        visited[child] = true;
                        next_frontier.push_back(child);
                    }
                if(next_frontier.empty()) break;
                frontier.swap(next_frontier);
                ++depth;
                width = std::max(width, frontier.size());
            }

            return {depth, static_cast<T>(width)};
        }

        template<std::unsigned_integral T> unsigned bandwidth(const graph<T>& adjacency, const uvec& position) {
            auto width{0u};

            for(uword node{0}; node < static_cast<uword>(adjacency.size()); ++node)
                for(const auto neighbour : adjacency[node]) {
                    const auto lhs = position(node), rhs = position(neighbour);
                    width = std::max(width, static_cast<unsigned>(lhs > rhs ? lhs - rhs : rhs - lhs));
                }

            return width;
        }
    } // namespace detail

    template<std::unsigned_integral T> uvec rcm(const graph<T>& adjacency) {
        const auto num_node = adjacency.size();

        uvec permutation(num_node, fill::none);
        if(0 == num_node) return permutation;

        const auto degree_list = adjacency.degrees();

        const auto by_degree = [&](const T lhs, const T rhs) { return degree_list[lhs] < degree_list[rhs] || (degree_list[lhs] == degree_list[rhs] && lhs < rhs); };

        std::vector<T> order(num_node);
        std::iota(order.begin(), order.end(), T{0});
        std::ranges::sort(order, by_degree);

        // GPS pseudo-peripheral vertex search.
        auto root = order.front();
        T depth{0}, width{0};

        // ReSharper disable once CppTooWideScope
        std::vector<T> frontier;
        std::vector<char> visited(num_node, false);

        while(true) {
            const auto [current_depth, current_width] = detail::bfs_levels(adjacency, root, frontier, visited);
            width = current_width;
            if(current_depth <= depth) break;
            depth = current_depth;
            root = *std::ranges::min_element(frontier, by_degree);
        }

        // The bandwidth of an RCM ordering is bounded by the width of the level structure it is
        // built from. Pseudo-peripheral vertices are plentiful, but their level structures differ
        // in width, so probe a bounded sample of the last level and prefer the narrowest one.
        // The sample skips the ends of the last level, those are the pseudo-peripheral vertices
        // with the widest level structures, and spreads evenly over its interior. This keeps the
        // extra work to a fixed number of breadth-first searches.
        auto best_root = root;
        auto best_width = width;

        // A last level holding a large share of the graph means a small diameter, where all level
        // structures have a similar width; skip probing then to avoid pointless searches.
        if(const auto level_size = frontier.size(); level_size > 1 && 2 * level_size < num_node) {
            constexpr std::size_t sample_limit = 4;
            const auto num_sample = std::min(sample_limit, level_size);

            std::vector<T> probe;
            for(std::size_t index{0}; index < num_sample; ++index) {
                const auto candidate = frontier[(index + 1) * (level_size - 1) / (num_sample + 1)];
                if(const auto candidate_width = detail::bfs_levels(adjacency, candidate, probe, visited).second; candidate_width < best_width) {
                    best_width = candidate_width;
                    best_root = candidate;
                }
            }
        }

        std::vector<T> traversal_queue, next_frontier;
        traversal_queue.reserve(num_node);
        next_frontier.reserve(num_node);

        const auto build = [&](const T start) {
            uvec result(num_node, fill::none);
            std::ranges::fill(visited, false);

            uword next_position{0};
            const auto traverse = [&](const T source) {
                traversal_queue.assign(1, source);
                visited[source] = true;

                for(std::size_t head{0}; head < traversal_queue.size(); ++head) {
                    const auto node = traversal_queue[head];
                    result(next_position++) = node;

                    next_frontier.clear();
                    for(const auto child : adjacency[node]) {
                        if(child == node || visited[child]) continue;
                        visited[child] = true;
                        next_frontier.push_back(child);
                    }

                    std::ranges::sort(next_frontier, by_degree);
                    suanpan::append_to(traversal_queue, next_frontier);
                }
            };

            traverse(start);
            for(const auto node : order)
                if(!visited[node]) traverse(node);

            std::ranges::reverse(result);
            return result;
        };

        permutation = build(root);

        if(best_root == root) return permutation;

        // Keep the old ordering unless the narrower level structure actually yields a smaller
        // bandwidth, so the optimisation can never make the result worse.
        auto candidate = build(best_root);

        if(detail::bandwidth(adjacency, sort_index(candidate)) < detail::bandwidth(adjacency, sort_index(permutation))) return candidate;

        return permutation;
    }

    /**
     * @brief Compute an RCM ordering together with the bandwidth of the reordered graph.
     *
     * @return A tuple containing the RCM permutation (new position to old label), its
     * inverse (old label to new position) and the bandwidth measured in the new
     * numbering. The graph is undirected, hence the lower and upper bandwidths are
     * identical and a single value is returned.
     */
    template<std::unsigned_integral T> std::tuple<uvec, uvec, unsigned> reorder(const graph<T>& adjacency) {
        auto permutation = rcm(adjacency);
        uvec position = sort_index(permutation);

        const auto bandwidth = detail::bandwidth(adjacency, position);

        return {std::move(permutation), std::move(position), bandwidth};
    }

    template<std::unsigned_integral T> std::vector<std::vector<T>> color_mis(const graph<T>& adjacency) {
        const auto num_node = adjacency.size();
        if(0 == num_node) return {};

        const auto degree_list = adjacency.degrees();

        std::vector<T> order(num_node);
        std::iota(order.begin(), order.end(), T{0});
        std::ranges::sort(order, [&](const T lhs, const T rhs) { return degree_list[lhs] > degree_list[rhs] || (degree_list[lhs] == degree_list[rhs] && lhs < rhs); });

        std::vector<T> color(num_node, num_node), mark(num_node, T{0});

        T stamp{0};
        for(const auto node : order) {
            ++stamp;
            for(const auto neighbour : adjacency[node])
                if(const auto neighbour_color = color[neighbour]; neighbour_color < num_node) mark[neighbour_color] = stamp;

            T candidate{0};
            while(candidate < num_node && mark[candidate] == stamp) ++candidate;
            color[node] = candidate;
        }

        return detail::to_color_map<T>(color);
    }

    template<std::unsigned_integral T> std::vector<std::vector<T>> color_jp(const graph<T>& adjacency) {
        const auto num_node = adjacency.size();
        if(0 == num_node) return {};

        std::vector<T> color(num_node, num_node);
        std::vector<std::uint64_t> priority(num_node);
        suanpan::for_each(num_node, [&](const std::uint64_t node) {
            auto hash = node + 0x9E3779B97F4A7C15ULL;
            hash = (hash ^ (hash >> 30U)) * 0xBF58476D1CE4E5B9ULL;
            hash = (hash ^ (hash >> 27U)) * 0x94D049BB133111EBULL;
            priority[node] = hash ^ (hash >> 31U);
        });

        std::vector<char> is_max(num_node);
        std::vector<T> maxima;
        maxima.reserve(num_node);

        T num_colored{0};
        while(num_colored < num_node) {
            suanpan::for_each(num_node, [&](const T node) {
                if(color[node] != num_node) {
                    is_max[node] = 0;
                    return;
                }

                const auto my_priority = priority[node];
                for(const auto neighbour : adjacency[node]) {
                    if(neighbour == node || color[neighbour] != num_node) continue;
                    if(const auto other_priority = priority[neighbour]; other_priority > my_priority || (other_priority == my_priority && neighbour < node)) {
                        is_max[node] = 0;
                        return;
                    }
                }

                is_max[node] = 1;
            });

            maxima.clear();
            for(T node{0}; node < num_node; ++node)
                if(is_max[node]) maxima.push_back(node);

            if(maxima.empty()) break;

            suanpan::for_each(maxima.size(), [&](const auto index) {
                const auto node = maxima[index];

                T candidate{0};
                while(true) {
                    auto occupied = false;
                    for(const auto neighbour : adjacency[node])
                        if(color[neighbour] == candidate) {
                            occupied = true;
                            break;
                        }
                    if(!occupied) break;
                    ++candidate;
                }

                color[node] = candidate;
            });

            num_colored += static_cast<T>(maxima.size());
        }

        return detail::to_color_map<T>(color);
    }
} // namespace suanpan

//! @}
